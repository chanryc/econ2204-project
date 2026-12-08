# Model Specification

Policy question: If AI automation raises the natural rate of unemployment and the Fed takes several years to recognize it, should the Fed's Taylor rule put more weight on inflation or on its estimate of the output gap?

Model Reference: Dynamic Aggregate Demand–Aggregate Supply (DAD–AS), Mankiw, *Macroeconomics*, Chapters 16 and 17.

## Units and timing

- All values are in percent, not decimals.
- Output (Y, Ȳ, Ȳ^F) is measured as a percent deviation from potential output before the shock, so all three start at 0.
- One period = one year.
- Year 0 is the starting steady state. The AI shock hits in year 1.
- Horizon: 40 years (years 0 to 40).

## Equations

1. Demand: `Y_t = Ȳ_t − α(r_t − ρ) + ε_t`
2. Fisher equation: `r_t = i_t − E_t π_{t+1}`
3. Okun's law: `Y_t − Ȳ_t = −κ(u_t − u^n_t)`
4. Phillips curve: `π_t = Eπ_t − β(u_t − u^n_t) + v_t`
5. Adaptive expectations: `Eπ_t = π_{t−1}` (so `E_t π_{t+1} = π_t`)
6. Taylor rule: `i_t = π_t + ρ + θ_π(π_t − π*_t) + θ_Y(Y_t − Ȳ^F_t)`

The Taylor rule follows Mankiw except that the Fed measures the output gap using its assumed potential output `Ȳ^F_t` instead of the true `Ȳ_t`. When `Ȳ^F_t = Ȳ_t`, equation 6 is the standard Mankiw rule.

## Variables

### Endogenous (solved each year)

| Symbol | Meaning |
|---|---|
| `Y_t` | Output |
| `u_t` | Unemployment rate |
| `π_t` | Inflation |
| `Eπ_t` | Expected inflation for year t (= `π_{t−1}`) |
| `i_t` | Nominal interest rate |
| `r_t` | Real interest rate |

### Exogenous (set by the scenario)

| Symbol | Meaning | Path |
|---|---|---|
| `u^n_t` | True natural rate of unemployment | 4.2 in year 0; 4.7 from year 1 on |
| `Ȳ_t` | True potential output | 0 in year 0; −1 from year 1 on |
| `û^n_t` | Natural rate the Fed assumes | 4.2 in years 0 to N − 1; 4.7 from year N on |
| `Ȳ^F_t` | Potential output the Fed assumes | 0 in years 0 to N − 1; −1 from year N on |
| `π*_t` | Inflation target | 2 in all years |
| `ε_t` | Demand shock | 0 in all years |
| `v_t` | Supply shock | 0 in all years |

### Predetermined

| Symbol | Meaning |
|---|---|
| `π_{t−1}` | Last year's inflation |

## Parameters

| Parameter | Meaning | Value | Source or reason |
|---|---|---|---|
| α | Demand response to the real interest rate | 1 | Textbook convention (Mankiw, Ch. 17) |
| ρ | Natural real interest rate | 2 | Textbook convention (Mankiw, Ch. 17) |
| κ | Okun's law coefficient | 2 | Textbook convention (Mankiw, Ch. 16) |
| β | Phillips curve slope (unemployment form) | 0.5 | Chosen so β/κ = 0.25, equal to the Phillips curve slope φ = 0.25 (Mankiw, Ch. 17) |
| θ_π, θ_Y | Taylor rule weights, gap-focused rule | 0.5, 1.0 | Federal Reserve Board, "Policy Rules and How Policymakers Use Them" (balanced-approach rule) |
| θ_π, θ_Y | Taylor rule weights, inflation-focused rule | 1.5, 0.2 | Assumed |

## The AI shock and the Fed's delay

- **AI shock: a 0.5-point rise in the natural rate of unemployment**, from 4.2 to 4.7 percent, starting in year 1 and lasting for the rest of the run (assumed).
- **Effect on potential output:** by Okun's law, potential output falls by κ × 0.5 = 2 × 0.5 = **1 percent**, so `Ȳ_t` goes from 0 to −1. This is a result of the 0.5-point shock, not a separate shock.
- Both paths come from Okun's law:
  - `Ȳ_t = −κ(u^n_t − 4.2)`
  - `Ȳ^F_t = −κ(û^n_t − 4.2)`
- **Delay N:** the year in which the Fed recognizes the shift. The Fed assumes 4.2 percent in years 1 to N − 1 and switches to 4.7 percent in year N. With N = 4, the Fed is wrong in years 1 to 3. Values: N = 2 and N = 4 (assumed).

## Initial conditions (year 0)

| Variable | Value | Reason |
|---|---|---|
| `π_0`, `Eπ_0` | 2 | Inflation and expectations at the target (textbook convention) |
| `Y_0`, `Ȳ_0`, `Ȳ^F_0` | 0 | Output at potential, measured from pre-shock potential |
| `u_0` | 4.2 | At the natural rate; FRED series UNRATECTMLR (4.15, rounded) |
| `r_0` | 2 | Equals ρ |
| `i_0` | 4 | Equals ρ + π* = 2 + 2 |

## Solving order (each year t = 1 to 40)

1. Set the exogenous values for year t: `u^n_t`, `Ȳ_t`, `û^n_t`, `Ȳ^F_t` (based on whether t < N), `π*_t = 2`, `ε_t = 0`, `v_t = 0`.
2. Expectations: `Eπ_t = π_{t−1}`.
3. Solve equations 1, 2, 3, 4 and 6 together for `Y_t`, `r_t`, `i_t`, `u_t`, `π_t` (they depend on each other within the same year).
4. Save the year's values and carry `π_t` forward as next year's `π_{t−1}`.

## Scenarios

All scenarios use the same 0.5-point AI shock in year 1 and the same parameters. Only the policy rule and the delay change.

| Scenario | Policy rule (θ_π, θ_Y) | Delay N | What changes |
|---|---|---|---|
| Baseline | Gap-focused (0.5, 1.0) | 4 | Fed uses the outdated natural rate in years 1 to 3 |
| Scenario 1: inflation-focused rule | Inflation-focused (1.5, 0.2) | 4 | Same shock and delay as the baseline; only the policy weights change, in all periods |
| Scenario 2: shorter delay | Both rules | 2 | Fed recognizes the shift in year 2 instead of year 4, so the mistake lasts 1 year instead of 3 |

Runs needed: gap-focused N = 4, inflation-focused N = 4, gap-focused N = 2, inflation-focused N = 2.

## Outputs

**Loss function** (used to compare the rules):

`Loss = Σ over all years of (π_t − 2)² + λ × (Y_t − Ȳ_t)²`, with λ = 1 as the weight on the output gap (assumed).

**Figure 1:** responses to the AI shock in four panels. Horizontal axis: years (0 to 40). Vertical axes: inflation `π_t` (percent), output gap `Y_t − Ȳ_t` (percent of potential), unemployment `u_t` (percent), real interest rate `r_t` (percent). Each panel shows the gap-focused and inflation-focused rules with N = 4.

**Table 1:** one row per rule and delay (N = 2 and 4), with columns for:
- total loss;
- peak inflation;
- total output lost (sum of negative output gaps, in percent-years);
- years until inflation is back within 0.1 point of 2 percent.

## Predictions to check

- Before year N: output above true potential, unemployment between 4.2 and 4.7, real rate below ρ, inflation above 2 percent, and inflation rising more slowly and by less under the inflation-focused rule.
- After year N: real rate above ρ, output below potential, unemployment above 4.7 for a while, and inflation returning to 2 percent, faster under the inflation-focused rule.
- The inflation-focused rule has the lower total loss, and its advantage grows with a longer delay N.

**Falsification:** the model disagrees with the theory if the gap-focused rule has an equal or lower total loss than the inflation-focused rule, or if inflation does not rise above 2 percent while the Fed uses its outdated estimate.
