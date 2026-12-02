"""Arrhenius fit, degradation rate, and plotting for Figures A-E."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

GAS_CONSTANT = 8.314462618  # J / (mol K)


def add_degradation_rate(df):
    """
    Average degradation rate (%/day) per condition: fade at the last checkpoint
    divided by its duration. A simple rate for comparing conditions, not a
    fitted rate constant.
    """
    group_cols = ["soc", "temperature_K", "sei_option"]
    rates = []
    for _, group in df.groupby(group_cols):
        group = group[group["storage_days"] > 0]
        if group.empty:
            continue
        last = group.loc[group["storage_days"].idxmax()]
        rate = last["capacity_fade_pct"] / last["storage_days"]
        rates.append(
            {
                "soc": last["soc"],
                "temperature_K": last["temperature_K"],
                "sei_option": last["sei_option"],
                "degradation_rate_pct_per_day": rate,
            }
        )
    rate_df = pd.DataFrame(rates)
    return df.merge(rate_df, on=group_cols, how="left")


def fit_arrhenius(df, soc_fixed, sei_option):
    """Fit ln(k) = ln(A) - Ea/(R T) at a fixed SOC. Returns Ea, R^2, and the points used."""
    subset = df[(df["soc"] == soc_fixed) & (df["sei_option"] == sei_option)]
    subset = subset.dropna(subset=["degradation_rate_pct_per_day"]).drop_duplicates("temperature_K")
    subset = subset.sort_values("temperature_K")

    inv_T = 1.0 / subset["temperature_K"].to_numpy()
    k = subset["degradation_rate_pct_per_day"].to_numpy()
    ln_k = np.log(k)

    slope, intercept = np.polyfit(inv_T, ln_k, 1)
    predicted = slope * inv_T + intercept
    ss_res = np.sum((ln_k - predicted) ** 2)
    ss_tot = np.sum((ln_k - ln_k.mean()) ** 2)
    r_squared = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    ea_j_per_mol = -slope * GAS_CONSTANT

    return {
        "soc": soc_fixed,
        "sei_option": sei_option,
        "slope": slope,
        "intercept": intercept,
        "ea_j_per_mol": ea_j_per_mol,
        "ea_kj_per_mol": ea_j_per_mol / 1000,
        "r_squared": r_squared,
        "inv_T": inv_T,
        "ln_k": ln_k,
        "temperatures_K": subset["temperature_K"].to_numpy(),
    }


def plot_baseline(sol, soc, save_path=None):
    """Figure A: voltage and SOC vs. time for the no-degradation baseline."""
    t_hours = sol["Time [s]"].entries / 3600
    v = sol["Terminal voltage [V]"].entries

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
    ax1.plot(t_hours, v)
    ax1.set_xlabel("Time [h]")
    ax1.set_ylabel("Terminal voltage [V]")
    ax1.set_title("Figure A1: Baseline voltage")

    ax2.plot(t_hours, soc)
    ax2.set_xlabel("Time [h]")
    ax2.set_ylabel("SOC [-]")
    ax2.set_title("Figure A2: Baseline SOC")

    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150)
    return fig


def plot_capacity_retention(df, sei_option, save_path=None):
    """Figure B: capacity retention vs. calendar time for all 9 SOC/T conditions."""
    subset = df[df["sei_option"] == sei_option].sort_values("storage_days")

    fig, ax = plt.subplots(figsize=(7, 5))
    for (soc, temp_K), group in subset.groupby(["soc", "temperature_K"]):
        label = f"{int(soc * 100)}% SOC, {temp_K - 273.15:.0f} C"
        ax.plot(group["storage_days"], group["capacity_retention_pct"], marker="o", label=label)

    ax.set_xlabel("Calendar time [days]")
    ax.set_ylabel("Capacity retention [%]")
    ax.set_title(f"Figure B: Capacity retention\n({sei_option} SEI)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150)
    return fig


def plot_sei_growth(df, sei_option, conditions, save_path=None):
    """Figure C: SEI thickness vs. calendar time for selected (soc, temperature_K) conditions."""
    subset = df[df["sei_option"] == sei_option].sort_values("storage_days")

    fig, ax = plt.subplots(figsize=(7, 5))
    for soc, temp_K in conditions:
        group = subset[(subset["soc"] == soc) & (subset["temperature_K"] == temp_K)]
        label = f"{int(soc * 100)}% SOC, {temp_K - 273.15:.0f} C"
        ax.plot(group["storage_days"], group["sei_thickness_m"] * 1e9, marker="o", label=label)

    ax.set_xlabel("Calendar time [days]")
    ax.set_ylabel("SEI thickness [nm]")
    ax.set_title(f"Figure C: SEI growth\n({sei_option} SEI)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150)
    return fig


def plot_arrhenius(fit_result, save_path=None):
    """Figure D: ln(k) vs 1/T with the fitted line, for one fixed SOC."""
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(fit_result["inv_T"], fit_result["ln_k"], label="simulated rate", zorder=3)

    x_line = np.linspace(fit_result["inv_T"].min(), fit_result["inv_T"].max(), 50)
    y_line = fit_result["slope"] * x_line + fit_result["intercept"]
    ax.plot(x_line, y_line, "--", color="gray", label="linear fit")

    ax.set_xlabel("1 / T [1/K]")
    ax.set_ylabel("ln(degradation rate)")
    soc_pct = int(fit_result["soc"] * 100)
    ax.set_title(
        f"Figure D: Arrhenius plot\n({fit_result['sei_option']} SEI, {soc_pct}% SOC)\n"
        f"apparent Ea = {fit_result['ea_kj_per_mol']:.1f} kJ/mol, R^2 = {fit_result['r_squared']:.2f}"
    )
    ax.legend()
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150)
    return fig


def plot_soc_dependence(df, sei_option, temperature_K, save_path=None):
    """Figure E: degradation rate / retention vs. storage SOC at a fixed temperature."""
    subset = df[(df["sei_option"] == sei_option) & (df["temperature_K"] == temperature_K)]
    subset = subset.dropna(subset=["degradation_rate_pct_per_day"]).drop_duplicates("soc").sort_values("soc")

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot(subset["soc"] * 100, subset["degradation_rate_pct_per_day"], marker="o")
    ax.set_xlabel("Storage SOC [%]")
    ax.set_ylabel("Apparent degradation rate [%/day]")
    ax.set_title(f"Figure E: SOC dependence\n({sei_option} SEI, {temperature_K - 273.15:.0f} C)")
    fig.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150)
    return fig
