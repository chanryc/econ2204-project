# AI Use Log

## 2026-12-04 — Project setup (Claude Code)
- Checked the Python environment.
- Created MODEL.md, PREDICTION.md, AI_LOG.md, data/, and output/.
- MODEL.md and PREDICTION.md are waiting for the student's specification and prediction.

## 2026-12-18 — Baseline simulation (Claude Code)
- Wrote simulation.py implementing only the six equations in MODEL.md, with all parameters in one config block and each line commented with its equation.
- Ran the gap-focused baseline (N = 4) and three sanity checks: zero-shock steady state, Period-1 values worked by hand, and variable directions after a small shock.
- Check 3 first used a small demand shock; changed to a small AI shock (0.1-point rise in the natural rate) at the student's request. All three checks passed. No parameters or equations were changed.

## 2026-12-19 — FRED initialization (Claude Code)
- Student chose FRED series UNRATECTMLR (percent, no unit conversion) as the starting natural-rate estimate. Percent change was not used because the model needs the level of the rate.
- Automated download from FRED failed (HTTP 403), so the student downloaded data/UNRATECTMLR.csv manually.
- Wrote data_simulation.py: sets u^n_0 = û^n_0 = u_0 = the 2026 average (4.15) and writes output/data_results.csv. At first it rounded to 4.2 (as MODEL.md does); the student then asked for no rounding, so the start is now 4.15.
- Only the natural rate comes from data. Inflation, output gap and interest rates still start at steady state. This run covers only the gap-focused N = 4 baseline.

## 2026-12-19 — Scenarios, sensitivity check and charts (Claude Code)
- Confirmed with the student how MODEL.md defines the scenarios: four runs (gap-focused and inflation-focused, each at N = 4 and N = 2). The theta_pi sensitivity check (1.0, 1.5, 2.0; theta_Y = 0.2; N = 4) is an addition, not a new scenario; the student chose N = 4 only.
- Added loss, Table 1, the sensitivity check, CSVs and two PNG charts (matplotlib installed) to simulation.py. Outputs are in output/.
- Choices made where MODEL.md was silent: output lost is shown as a positive number; "years until within 0.1" is the first year from which inflation stays within the band (0 = never left it).
- These scenario outputs start from natural rate 4.2 (teaching value); only output/data_results.csv starts from 4.15.
- Compared results with PREDICTION.md variable by variable. Every prediction matched in direction. The gap-focused rule has not reached its long-run values by year 40, and unemployment stays above the new natural rate through year 40.
- Suggested two limitations for the policy note: backward-looking expectations with an exogenous recognition date, and no AI productivity channel.
- Committed and pushed everything to the add-simulation branch.
