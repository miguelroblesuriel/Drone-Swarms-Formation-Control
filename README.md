# State Estimation of Formation Control Systems

MATLAB project for **EE4850 Estimation and Detection** (TU Delft).

Seven agents in 2D (three fixed, four mobile) reach a target formation with a distributed control law, using noisy relative measurements. Three state estimators are compared: **MLE**, **Kalman filter** and **Joint Kalman filter**.

## Files

- `ED_Formation_ControlQ1.m`: noiseless formation control.
- `ED_Formation_ControlQ2Q3.m`: noisy control, estimators and Monte Carlo analysis.
- `report/`: LaTeX source and PDF of the report.

## Usage

1. Place `data.mat` (provided by the course) next to the scripts.
2. Run `ED_Formation_ControlQ1.m` or `ED_Formation_ControlQ2Q3.m` in MATLAB.
3. In Q2/Q3, set `T_values` (measurements per period) and `nTrials` (Monte Carlo trial counts) at the top.

## Authors

Miguel Robles Uriel · Nicolás Cárdenas Chiva
