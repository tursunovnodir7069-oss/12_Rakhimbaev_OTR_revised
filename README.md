# Supplementary Material S1

**Paper:** Comparison of In-Cavity and Rim-Mounted Tyre Sensors on Haul Trucks with an Ideal-Gas Plausibility Check and a Simulated Hysteresis Spray-Cooling Controller

**Authors:** Zakhidjan Rakhimbaev, Obid Ashurov and Shokhrukh Abdimurodov

Submitted to the International Conference on Applied Innovations in IT (ICAIIT).

The 84 dump-point tyre temperatures of Fig. 2 and Python scripts for the two-way ANOVA (eta2 and partial eta2), paired tests, Newey-West standard error and mixed model, and for the lumped thermal model with hysteresis relay, Arrhenius ageing index, sensitivity analysis and baselines (RK4, 10-s step).

## Contents and how to run

The full list of files, what each one reproduces and the run commands are in [README.txt](README.txt) (also reproduced below).

```text
Supplementary Material S1
Paper:   Comparison of In-Cavity and Rim-Mounted Tyre Sensors on Haul Trucks with an Ideal-Gas Plausibility Check and a Simulated Hysteresis Spray-Cooling Controller
Authors: Zakhidjan Rakhimbaev, Obid Ashurov and Shokhrukh Abdimurodov
Submitted to the International Conference on Applied Innovations in IT (ICAIIT).

Contents and what each file reproduces
  dump_point_temperatures.csv   the 84 dump-point readings of Fig. 2 (6 tyre positions x 7 haul cycles x 2 systems)
  p12_stats.py         Sect. 3.2-3.3 and Table 2: means, two-way ANOVA (F, eta2 and partial eta2), cycle and position
                       paired t-tests (23.0 C, 95% CI 21.3-24.6), Newey-West interval (21.0-24.9 C), mixed model
                       (23.0 +- 3.8 C), trends (KODA 0.98, TMS 0.21 C per cycle, p = 0.04); Sect. 2.5: Gay-Lussac slope,
                       ideal value 0.0306 bar/K and Monte Carlo uncertainty +-0.009 bar/K (20,000 draws, seed 2026)
  p12_thermal.py       Sect. 2.6 and 3.4, Tables 3-4: lumped thermal model of Eq. (5) (classical RK4, 10-s step),
                       hysteresis relay of Eq. (6), Arrhenius index of Eq. (7) (3.98 -> 2.05, -48%), water 0.535 m3 per tyre and shift, sensitivity analysis,
                       continuous spraying and relay without hysteresis (noise runs: seeds 0-49)
Note: the cycle-mean pressures in p12_stats.py are reconstructed from the end values 9.18 -> 9.35 bar and the reported slope.
Run:  python3 p12_stats.py ; python3 p12_thermal.py

Added in version 1.1.0 (round-4 revision)
  p12_calibration.py   Sects. 2.6 and 3.3: ridge-penalised calibration on cycles 1-4 and prediction of cycles 5-7
  p12_sampling.py      Sect. 3.4 and Table 3: controller sampling interval (10-120 s), noise, width of the hysteresis band
  p12_results_calibration.txt, p12_results_sampling.txt   their outputs
Run:  python3 p12_calibration.py ; python3 p12_sampling.py
Note: p12_sampling.py computes the 48-min cycle phases in whole seconds and gives nine activations and 0.534 m3 in the base
case, as in the paper; p12_thermal.py computes them in floating-point hours and gives ten activations and 0.535 m3.

Added for round 5
  p12_round5.py        Table 3: controller sensitivity to tau = 0.8-5 h; Sect. 3.3: six fitted starting temperatures
  p12_results_round5.txt   its output.   Run:  python3 p12_round5.py

Requirements: Python 3.10 or later and the packages in requirements.txt
(tested with Python 3.13, numpy 2.5, scipy 1.18, pandas 3.0, statsmodels 0.15).
Section, table and equation numbers refer to the revised version of the paper.

License: code under the MIT License, data files under CC BY 4.0 (see LICENSE).
Please cite the paper and this record (DOI on the Zenodo page).
```

## License

Code (`*.py`) is released under the MIT License; data files (`*.csv`, `*.json`) under CC BY 4.0. See [LICENSE](LICENSE).

## How to cite

Please cite the paper and the archived version of this repository on Zenodo (DOI shown on the Zenodo record).
