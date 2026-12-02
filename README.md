# PyBaMM Calendar-Aging Lab

A PyBaMM study of how storage SOC and temperature affect calendar aging in a
lithium-ion cell through SEI growth and loss of lithium inventory (LLI). Limited to
a baseline model and calendar aging only (no cycle aging, LAM, plating, or parameter
estimation).

## 1. Motivation

Batteries spend a lot of their life sitting idle: parked EVs, grid storage between
dispatch, devices in a drawer. They still lose capacity while stored, mostly because
SEI keeps growing on the negative electrode and consumes cyclable lithium. How fast
that happens depends on the storage conditions.

## 2. Research question

**How do storage SOC and temperature influence calendar aging and SEI-driven
capacity loss in a lithium-ion battery?**

Mechanism: **SEI growth → consumption of cyclable lithium → LLI → capacity fade.**

## 3. Model

- PyBaMM 26.8.0.0, `pybamm.lithium_ion.SPM`, isothermal
- Parameter set: `"Chen2020"`
- SEI: `"solvent-diffusion limited"` as the primary mechanism, compared against
  `"reaction limited"` and `"electron-migration limited"`. `LLI [%]` is tracked
  automatically once SEI is on.

## 4. Experimental matrix

| | 30% SOC | 60% SOC | 90% SOC |
|---|---:|---:|---:|
| 25 °C (298.15 K) | ✓ | ✓ | ✓ |
| 35 °C (308.15 K) | ✓ | ✓ | ✓ |
| 45 °C (318.15 K) | ✓ | ✓ | ✓ |

Each cell starts at its storage SOC and is stored for 1, 3, 6, and 12 months
(1 month = 30 days). Every (SOC, temperature, duration) point is a separate fresh
cell, so a capacity check never affects a later storage period.

**Capacity check:** recharge fully (1C to 4.2 V, hold to C/20), then discharge at
C/3 to 2.5 V. The recharge matters because discharging straight from a low storage
SOC would read a smaller capacity that has nothing to do with degradation.

## 5. Outputs

`results/data/calendar_aging_full.csv` (combined from the three per-SEI-model CSVs):

| column | meaning |
|---|---|
| `soc`, `temperature_K` | storage condition |
| `storage_hours`, `storage_days` | time in storage |
| `sei_option` | SEI model |
| `capacity_ah` | capacity from the reference discharge |
| `initial_capacity_ah` | same condition's t=0 capacity |
| `capacity_retention_pct`, `capacity_fade_pct` | see below |
| `sei_thickness_m` | average negative-electrode SEI thickness |
| `lli_pct` | loss of lithium inventory (%) |
| `degradation_rate_pct_per_day` | added in `03_analysis.ipynb` |

## 6. Key equations

```
Capacity retention (%) = Q_after_storage / Q_initial × 100
Capacity fade (%)      = (1 - Q_after_storage / Q_initial) × 100
```

Degradation rate (Figures D and E), the average rate over 12 months:

```
k = capacity_fade_pct(12 months) / 360 days
```

Arrhenius fit at fixed SOC:

```
ln(k) = ln(A) - Ea / (R T)          =>  Ea = -slope × R
```

This gives an apparent Ea for this model and parameter set, not the true SEI
reaction activation energy.

## 7. Results

### Figure A — Baseline

![Figure A](results/figures/figureA_baseline.png)

No-degradation SPM: 1C charge, hold at 4.2 V, rest, 1C discharge to 2.7 V, rest.
Voltage and SOC look as expected, so the base model works before adding SEI.

### Figure B — Capacity retention vs. calendar time

![Figure B](results/figures/figureB_capacity_retention.png)

### Figure C — SEI growth vs. calendar time

![Figure C](results/figures/figureC_sei_growth.png)

With solvent-diffusion limited SEI, all nine curves overlap and every condition loses
about 1.47% after 12 months. Chen2020 sets the SEI activation energy to 0, so
PyBaMM's Arrhenius term is always 1. The solvent-diffusion rate
(`j_sei = -D_sol * c_sol * F / L_sei`) has no other temperature or potential term, so
it can't respond to SOC or temperature. This comes from the parameter set, not a
bug.

### Figure D — Arrhenius fit at 60% SOC

| Solvent-diffusion limited | Reaction limited | Electron-migration limited |
|---|---|---|
| ![Figure D1](results/figures/figureD1_arrhenius_solvent_diffusion.png) | ![Figure D2](results/figures/figureD2_arrhenius_reaction_limited.png) | ![Figure D3](results/figures/figureD3_arrhenius_electron_migration.png) |

Solvent-diffusion limited gives Ea ≈ 0, as expected. Reaction-limited gives a clean
fit (R² ≈ 1.00) but a negative Ea of about -13 kJ/mol, so higher temperature
slightly slows SEI growth. With Ea = 0, the only temperature dependence left is the
`F/(RT)` term in the reaction-limited rate law, and it shrinks as T goes up.
Electron-migration limited (`j_sei = κ (Δφ - U_sei) / L_sei`) also gives Ea ≈ 0:
with Ea = 0 its rate law has no temperature term at all.

### Figure E — SOC dependence at 25 °C

| Solvent-diffusion limited | Reaction limited | Electron-migration limited |
|---|---|---|
| ![Figure E1](results/figures/figureE1_soc_dependence_solvent_diffusion.png) | ![Figure E2](results/figures/figureE2_soc_dependence_reaction_limited.png) | ![Figure E3](results/figures/figureE3_soc_dependence_electron_migration.png) |

Solvent-diffusion limited is flat (the small variation is solver noise). For
reaction-limited, the degradation rate is about 5x higher at 90% SOC than at 30%.
Higher SOC means a lower anode potential, which increases the driving force for SEI
formation. Electron-migration limited also rises with SOC, but only ~1.2x from 30% to
90%: its rate is linear in the driving force `U_sei - Δφ` rather than exponential, and
the 1/L_sei dependence gives sqrt(t)-like growth that damps it further.

### SEI model comparison (12 months)

| SEI model | SEI thickness | 12-month fade | Responds to T | Responds to SOC |
|---|---:|---:|---|---|
| Solvent-diffusion limited | ~45 nm | ~1.47% (all conditions) | no | no |
| Reaction limited | 129–792 nm | 4.6–29% | yes (slightly slower when hot) | strongly (~5x) |
| Electron-migration limited | 26–30 nm | 0.77–0.92% | no | weakly (~1.2x) |

Reaction-limited SEI grows much thicker and causes far more fade than the other two,
and it's the only one that responds to temperature. So the choice of
rate-limiting step changes both how much the cell degrades and which conditions
matter. Full table in `notebooks/03_analysis.ipynb`.

### Sensitivity: non-zero SEI activation energy (`notebooks/04_...`)

Kept separate from the main results. I copied the SEI activation energy from
PyBaMM's OKane2022 set (38 kJ/mol) onto Chen2020 and ran 60% SOC at 15/25/35/45 °C.
All three SEI models now fade faster at higher temperature, which confirms the flat
result above comes from Chen2020's Ea = 0. The fitted Ea comes back lower than 38
kJ/mol (~21 for solvent-diffusion limited, ~22 for electron-migration limited, ~24
for reaction-limited) because of the sqrt(t) growth law for the first two and the
negative `F/(RT)` effect for reaction-limited.

## 8. Limitations

- SPM ignores concentration and potential gradients through the electrode thickness.
- Isothermal, so no self-heating or thermal transients.
- Results depend on Chen2020's specific values, especially SEI activation energy = 0.
  Another parameter set could give a normal Arrhenius trend.
- The degradation rate and Ea are simple fits over the simulated time range. They're
  useful for comparing conditions here, not as literature values.
- No experimental data was used for fitting or validation.

## 9. Reproducibility

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Python 3.12.2, PyBaMM 26.8.0.0 (pinned versions in `requirements.txt`). Run the
notebooks in order:

1. `notebooks/01_baseline.ipynb`: baseline (Figure A)
2. `notebooks/02_calendar_aging.ipynb`: sweep, saves data to `results/data/`
3. `notebooks/03_analysis.ipynb`: Figures B–E and SEI model comparison
4. `notebooks/04_sei_activation_energy_sensitivity.ipynb`: optional sensitivity test

Or headless: `jupyter nbconvert --to notebook --execute --inplace notebooks/01_baseline.ipynb`

## Repository layout

```
pybamm-degradation-lab/
├── README.md
├── requirements.txt
├── notebooks/
│   ├── 01_baseline.ipynb
│   ├── 02_calendar_aging.ipynb
│   ├── 03_analysis.ipynb
│   └── 04_sei_activation_energy_sensitivity.ipynb
├── src/
│   ├── calendar_aging.py   # simulation helpers
│   └── analysis.py         # Arrhenius fit + plotting
└── results/
    ├── data/                # raw CSVs
    └── figures/             # PNGs
```
