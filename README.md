# trace-pfoa-native-interface

Code and data for the manuscript "A charged native air–water interface sets the salt and pH response of trace PFOA adsorption" (P. Kulkarni, in preparation for *Environmental Science & Technology*).

The model treats the bare air–water interface as charge-regulated. Its four site constants are calibrated on published bubble zeta potentials only, and one constant for PFOA is fitted to column transport. Everything else in the paper is a prediction, and the scripts here recompute those numbers and figures.

## Layout

The folders mirror the working project, so every script runs from its own folder with the relative paths it already uses.

| Folder | What it holds |
|---|---|
| `02_analysis/` | Model code: the charge-regulated native interface (`regulated_interface.py`, `model_calculator.py`, calibration members E1–E4), the impurity closure, the image-charge correction (`beyond_mean_field.py`) and earlier analysis scripts |
| `02_analysis/checks/fix_combinations/` | The minimal model and the combination grid (`coh_q.py`, `combos.py`, `le_massaction.py`); `combos_results.json` holds every number used |
| `02_analysis/checks/trace_paper/` | `trace_numbers.py` recomputes every trace number in the paper with the minimal model (output in `trace_numbers.txt` and `.json`) |
| `02_analysis/checks/na_gap_checks/`, `hybrid_high_conc/`, `calcium_datasets/` | Sodium checks, the hybrid bracket (Supporting Information only) and the calcium surface-tension tests |
| `02_analysis/checks/neutral_md/` | Lateral structure (rafts) of the neutral PFOA monolayers against the anionic one (`raft_analysis.py`, `raft_summary.txt`) |
| `05_findings/` | Data read from published figures and tables (bubble zeta potentials, PFOA coefficients, surface tension), each with its source |
| `07_manuscript/` | Figure scripts (`v08/` for figures carried over, `v1.0_est/figures_src/` for the new ones) |
| `15_simulations/setup/` | GROMACS set-up, queue and analysis scripts, `.mdp` files and the TIP4P/2005 topology |
| `15_simulations/runs/` | Per-run inputs (`start.gro`, `topol.top`, force-field `.itp`) and the text outputs used by the figures. Trajectories (about 1.5 GB) are not included |

## Running

```
pip install -r requirements.txt
cd 02_analysis/checks/fix_combinations && python combos.py all && python summarise.py
cd ../trace_paper && python trace_numbers.py
```

Then run the figure scripts. `trace_numbers.py` takes about a minute and reproduces `trace_numbers.txt` exactly.

The molecular dynamics scripts need GROMACS 2024 in a conda environment called `md` (see `15_simulations/setup/01_install.sh`) and `export PFAS_ROOT=<path to this repository>`.

## Data

All experimental values are from published work and are cited in the paper and in the files in `05_findings/`. Values read from figures carry the uncertainties stated in the paper's Supporting Information.

## Licence

MIT, see `LICENSE`.
