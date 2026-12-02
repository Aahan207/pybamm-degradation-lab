"""
Simulation helpers for the calendar-aging study (PyBaMM 26.8.0.0).

Notes on this PyBaMM version:
  - LLI [%] is tracked automatically once an SEI option is set.
  - Experiment steps only take seconds/minutes/hours, so months are given in hours.
  - Use "X-averaged negative SEI thickness [m]" for one value per time point.
"""

import numpy as np
import pandas as pd
import pybamm

MONTH_HOURS = 30 * 24  # 1 month = 30 days

REFERENCE_DISCHARGE_C_RATE = "C/3"
REFERENCE_DISCHARGE_CUTOFF_V = 2.5


def build_model(sei_option="solvent-diffusion limited"):
    """Isothermal SPM with SEI degradation enabled (or 'none' for no degradation)."""
    return pybamm.lithium_ion.SPM({"SEI": sei_option})


def run_baseline(parameter_values=None):
    """No-degradation charge/hold/rest/discharge/rest cycle, starting from an empty cell."""
    model = build_model(sei_option="none")
    if parameter_values is None:
        parameter_values = pybamm.ParameterValues("Chen2020")

    experiment = pybamm.Experiment(
        [
            "Charge at 1C until 4.2 V",
            "Hold at 4.2 V until C/20",
            "Rest for 1 hour",
            "Discharge at 1C until 2.7 V",
            "Rest for 1 hour",
        ]
    )
    sim = pybamm.Simulation(model, parameter_values=parameter_values, experiment=experiment)
    sol = sim.solve(initial_soc=0.0)
    return sol, parameter_values


def compute_soc(sol, parameter_values, initial_soc):
    """SOC(t) from discharge capacity / nominal capacity (the SPM has no SOC variable)."""
    nominal_capacity_ah = parameter_values["Nominal cell capacity [A.h]"]
    discharge_capacity_ah = sol["Discharge capacity [A.h]"].entries
    return initial_soc - discharge_capacity_ah / nominal_capacity_ah


def run_calendar_aging_condition(
    soc, temperature_K, storage_hours, sei_option="solvent-diffusion limited", parameter_values=None
):
    """
    Start a fresh cell at `soc`, rest it at `temperature_K` for `storage_hours`,
    then recharge to full and discharge at C/3 to 2.5 V to measure capacity.

    The recharge makes capacity comparable across storage SOCs. Otherwise a cell
    stored at low SOC would just read a lower capacity.
    """
    if parameter_values is None:
        parameter_values = pybamm.ParameterValues("Chen2020")

    model = build_model(sei_option=sei_option)

    reference_check_steps = [
        "Charge at 1C until 4.2 V",
        "Hold at 4.2 V until C/20",
        f"Discharge at {REFERENCE_DISCHARGE_C_RATE} until {REFERENCE_DISCHARGE_CUTOFF_V} V",
    ]
    if storage_hours > 0:
        steps = [f"Rest for {storage_hours} hours"] + reference_check_steps
    else:
        # pybamm rejects zero-length rests, so t=0 goes straight to the capacity check
        steps = reference_check_steps

    experiment = pybamm.Experiment(steps, temperature=temperature_K)
    sim = pybamm.Simulation(model, parameter_values=parameter_values, experiment=experiment)
    sol = sim.solve(initial_soc=soc)

    storage_sol = sol.cycles[0].steps[0]
    discharge_sol = sol.cycles[-1].steps[0]

    discharge_capacity = discharge_sol["Discharge capacity [A.h]"].entries
    capacity_ah = float(discharge_capacity[-1] - discharge_capacity[0])
    sei_thickness_m = float(storage_sol["X-averaged negative SEI thickness [m]"].entries[-1])
    lli_pct = float(storage_sol["LLI [%]"].entries[-1])

    return {
        "soc": soc,
        "temperature_K": temperature_K,
        "storage_hours": storage_hours,
        "storage_days": storage_hours / 24,
        "sei_option": sei_option,
        "capacity_ah": capacity_ah,
        "sei_thickness_m": sei_thickness_m,
        "lli_pct": lli_pct,
    }


def run_calendar_aging_sweep(
    soc_list, temperature_list_K, storage_hours_list, sei_option="solvent-diffusion limited", parameter_values=None
):
    """
    Run every (soc, temperature, storage_hours) combination, plus t=0 for each
    (soc, temperature) pair. Retention and fade are measured against that
    pair's own t=0 capacity.
    """
    if parameter_values is None:
        parameter_values = pybamm.ParameterValues("Chen2020")

    rows = []
    for soc in soc_list:
        for temperature_K in temperature_list_K:
            hours_with_zero = sorted(set([0] + list(storage_hours_list)))
            for storage_hours in hours_with_zero:
                result = run_calendar_aging_condition(
                    soc=soc,
                    temperature_K=temperature_K,
                    storage_hours=storage_hours,
                    sei_option=sei_option,
                    parameter_values=parameter_values,
                )
                rows.append(result)

    df = pd.DataFrame(rows)

    initial_capacity = (
        df[df["storage_hours"] == 0]
        .set_index(["soc", "temperature_K"])["capacity_ah"]
        .rename("initial_capacity_ah")
    )
    df = df.join(initial_capacity, on=["soc", "temperature_K"])
    df["capacity_retention_pct"] = 100 * df["capacity_ah"] / df["initial_capacity_ah"]
    df["capacity_fade_pct"] = 100 - df["capacity_retention_pct"]

    return df
