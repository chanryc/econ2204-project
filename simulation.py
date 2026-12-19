"""
simulation.py  --  DAD-AS model from MODEL.md (baseline run + sanity checks)

Run with:   python3 simulation.py
  Needs matplotlib only for the PNG charts (pip3 install matplotlib).
  Section 1 = baseline + 3 sanity checks (printed).  Section 2 = MODEL.md scenarios,
  Table 1, theta_pi sensitivity (N=4), CSVs and PNGs saved in output/.

Equations (numbering follows MODEL.md):
  (1) Demand:       Y_t - Ybar_t = -alpha*(r_t - rho) + eps_t
  (2) Fisher:       r_t = i_t - pi_t               (since E_t pi_{t+1} = pi_t)
  (3) Okun:         Y_t - Ybar_t = -kappa*(u_t - un_t)
  (4) Phillips:     pi_t = Epi_t - beta*(u_t - un_t) + v_t
  (5) Adaptive:     Epi_t = pi_{t-1}
  (6) Taylor rule:  i_t = pi_t + rho + th_pi*(pi_t - pistar) + th_Y*(Y_t - YbarF_t)
"""

# =====================================================================
# CONFIGURATION  (every parameter, starting value and scenario input)
# =====================================================================

# --- Parameters ---
ALPHA = 1.0      # demand response to the real interest rate
RHO   = 2.0      # natural real interest rate
KAPPA = 2.0      # Okun's law coefficient
BETA  = 0.5      # Phillips curve slope (unemployment form)

# --- Policy rule weights (baseline = gap-focused rule) ---
THETA_PI = 0.5   # weight on inflation gap in Taylor rule
THETA_Y  = 1.0   # weight on (Fed-perceived) output gap in Taylor rule

# --- Timing ---
T_END = 40       # last year simulated (years 0..40)
N     = 4        # year the Fed recognizes the shift (Fed wrong in years 1..N-1)

# --- Year-0 steady state ---
U_N_0   = 4.2    # natural rate of unemployment before the shock
PI_0    = 2.0    # inflation in year 0
U_0     = 4.2    # unemployment in year 0
Y_0     = 0.0    # output in year 0
R_0     = 2.0    # real interest rate in year 0 (= rho)
I_0     = 4.0    # nominal interest rate in year 0 (= rho + pistar)

# --- Scenario inputs ---
AI_SHOCK   = 0.5   # rise in natural rate of unemployment from year 1 on
PI_STAR    = 2.0   # inflation target (all years)
EPS_PATH   = {}    # demand shock by year, e.g. {1: 0.1}; missing years = 0
V_PATH     = {}    # supply shock by year;                missing years = 0


# --- Scenarios from MODEL.md ("Scenarios" section): the four required runs ---
INFL_THETA_PI = 1.5   # inflation-focused rule: weight on inflation gap (assumed)
INFL_THETA_Y  = 0.2   # inflation-focused rule: weight on output gap (assumed)
SCENARIOS = [         # (id, label, theta_pi, theta_Y, N)
    ("baseline", "Baseline: gap-focused, N=4",        THETA_PI,      THETA_Y,      4),
    ("scen1",    "Scenario 1: inflation-focused, N=4", INFL_THETA_PI, INFL_THETA_Y, 4),
    ("scen2_gap", "Scenario 2: gap-focused, N=2",      THETA_PI,      THETA_Y,      2),
    ("scen2_infl", "Scenario 2: inflation-focused, N=2", INFL_THETA_PI, INFL_THETA_Y, 2),
]

# --- Loss and Table 1 settings (MODEL.md "Outputs") ---
LAMBDA      = 1.0   # weight on the squared output gap in the loss
RETURN_BAND = 0.1   # "back to target" = within this many points of PI_STAR

# --- Sensitivity check (requested addition, not a new scenario): vary theta_pi ---
SENS_THETA_PI = [1.0, 1.5, 2.0]   # inflation weights to try
SENS_THETA_Y  = 0.2               # held fixed
SENS_N        = 4                 # held fixed

OUTPUT_DIR = "output"             # CSVs and PNGs are saved here

# Tolerance for "is this number zero / equal" in sanity checks
TOL = 1e-9

# Small AI shock used in sanity check 3: a 0.1-point rise in the natural rate
# of unemployment (instead of the full AI_SHOCK), same Fed delay N
SMALL_SHOCK_SIZE = 0.1

# =====================================================================
# MODEL
# =====================================================================

def exogenous(t, ai_shock, n_delay, eps_path, v_path):
    """Return the exogenous values for year t."""
    un_t = U_N_0 + (ai_shock if t >= 1 else 0.0)            # true natural rate
    ybar_t = -KAPPA * (un_t - U_N_0)                          # Okun: true potential
    unF_t = U_N_0 + (ai_shock if t >= n_delay else 0.0)      # Fed's assumed natural rate
    ybarF_t = -KAPPA * (unF_t - U_N_0)                        # Okun: Fed's potential
    eps_t = eps_path.get(t, 0.0)
    v_t = v_path.get(t, 0.0)
    return un_t, ybar_t, ybarF_t, eps_t, v_t


def solve_year(pi_prev, un_t, ybar_t, ybarF_t, eps_t, v_t,
               th_pi=None, th_y=None):
    """
    Solve equations (1),(2),(3),(4),(6) together for one year, given eq (5).
    Substituting (5),(4),(2),(6) into (1) leaves one linear equation in the
    output gap g = Y - Ybar:

      (4)+(5): pi = pi_prev + (BETA/KAPPA)*g + v          [uses (3) for u - un]
      (2)+(6): r - rho = th_pi*(pi - pistar) + th_y*(Y - YbarF)
      (1):     g = -ALPHA*(r - rho) + eps
    """
    th_pi = THETA_PI if th_pi is None else th_pi
    th_y = THETA_Y if th_y is None else th_y
    s = BETA / KAPPA
    # g*(1 + ALPHA*th_pi*s + ALPHA*th_y)
    #     = -ALPHA*[th_pi*(pi_prev + v - pistar) + th_y*(ybar - ybarF)] + eps
    numer = (-ALPHA * (th_pi * (pi_prev + v_t - PI_STAR) + th_y * (ybar_t - ybarF_t))
             + eps_t)
    denom = 1.0 + ALPHA * th_pi * s + ALPHA * th_y
    g = numer / denom                          # output gap, Y - Ybar
    Y = ybar_t + g                             # from (1)
    u = un_t - g / KAPPA                       # (3) Okun's law
    Epi = pi_prev                              # (5) adaptive expectations
    pi = Epi - BETA * (u - un_t) + v_t         # (4) Phillips curve
    i = pi + RHO + th_pi * (pi - PI_STAR) + th_y * (Y - ybarF_t)   # (6) Taylor rule
    r = i - pi                                 # (2) Fisher (E_t pi_{t+1} = pi_t)
    return dict(Y=Y, u=u, pi=pi, Epi=Epi, i=i, r=r, gap=g)


def run(th_pi=None, th_y=None, n_delay=None, ai_shock=None,
        eps_path=None, v_path=None):
    """Simulate years 0..T_END. Returns a list of dicts, one per year."""
    th_pi = THETA_PI if th_pi is None else th_pi
    th_y = THETA_Y if th_y is None else th_y
    n_delay = N if n_delay is None else n_delay
    ai_shock = AI_SHOCK if ai_shock is None else ai_shock
    eps_path = EPS_PATH if eps_path is None else eps_path
    v_path = V_PATH if v_path is None else v_path

    path = [dict(t=0, Y=Y_0, u=U_0, pi=PI_0, Epi=PI_0, i=I_0, r=R_0, gap=0.0,
                 ybar=0.0, ybarF=0.0)]
    for t in range(1, T_END + 1):
        un_t, ybar_t, ybarF_t, eps_t, v_t = exogenous(t, ai_shock, n_delay, eps_path, v_path)
        sol = solve_year(path[-1]["pi"], un_t, ybar_t, ybarF_t, eps_t, v_t, th_pi, th_y)
        sol.update(t=t, ybar=ybar_t, ybarF=ybarF_t)
        path.append(sol)
    return path

# =====================================================================
# OUTPUT HELPERS
# =====================================================================

def print_table(path, years):
    print(f"{'year':>4} {'Y':>8} {'Ybar':>6} {'YbarF':>6} {'gap Y-Ybar':>11} "
          f"{'u':>7} {'pi':>8} {'i':>8} {'r':>8}")
    for row in path:
        if row["t"] in years:
            print(f"{row['t']:>4} {row['Y']:>8.4f} {row['ybar']:>6.1f} {row['ybarF']:>6.1f} "
                  f"{row['gap']:>11.4f} {row['u']:>7.4f} {row['pi']:>8.4f} "
                  f"{row['i']:>8.4f} {row['r']:>8.4f}")


def verdict(ok):
    return "PASS" if ok else "FAIL"


# =====================================================================
# LOSS, TABLE 1 METRICS, SAVING
# =====================================================================
import csv
import os


def total_loss(path):
    """Loss = sum over years of (pi_t - 2)^2 + LAMBDA*(Y_t - Ybar_t)^2."""
    return sum((r["pi"] - PI_STAR) ** 2 + LAMBDA * r["gap"] ** 2 for r in path)


def table1_metrics(path):
    """The four Table 1 columns from MODEL.md for one run."""
    peak_pi = max(r["pi"] for r in path)
    # Output lost: sum of NEGATIVE output gaps, reported as a positive number (percent-years)
    out_lost = -sum(r["gap"] for r in path if r["gap"] < 0)
    # Year from which inflation is (and stays) within RETURN_BAND of the target.
    # 0 = it never left the band after the shock; None = not back by T_END.
    back = None
    for t in range(1, T_END + 1):
        if all(abs(r["pi"] - PI_STAR) <= RETURN_BAND for r in path if r["t"] >= t):
            back = 0 if t == 1 else t
            break
    return dict(loss=total_loss(path), peak_pi=peak_pi, out_lost=out_lost, back_year=back)


def save_csv(filename, header, rows):
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    out = os.path.join(OUTPUT_DIR, filename)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    return out


SOURCE_NOTE = ("Source: author's simulation of the DAD-AS model in MODEL.md (Mankiw, Macroeconomics, "
               "Ch. 16-17).\nParameters: alpha=1, rho=2, kappa=2, beta=0.5. Gap-focused rule "
               "(theta_pi=0.5, theta_Y=1.0): Federal Reserve Board balanced-approach rule. "
               "Inflation-focused rule: assumed weights.\nAI shock: natural rate +0.5 pt in year 1 "
               "(assumed); starting natural rate 4.2% (FRED UNRATECTMLR, rounded).")


def _style(ax):
    """Quiet axes: no top/right spines, light grid, secondary-ink ticks."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.grid(True, color="#e5e5e5", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors="#666666", labelsize=9)


def make_figure1(runs):
    """Figure 1: gap-focused vs inflation-focused, N=4, four panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#191919", "#666666"
    gap_run, infl_run = runs["baseline"], runs["scen1"]
    panels = [
        ("pi", "Inflation", "Inflation, \u03c0 (percent per year)", PI_STAR, "target 2%"),
        ("gap", "Output gap", "Output gap, Y \u2212 \u0232 (percent of potential)", 0.0, "0"),
        ("u", "Unemployment", "Unemployment rate, u (percent)", U_N_0 + AI_SHOCK, "new natural rate 4.7%"),
        ("r", "Real interest rate", "Real interest rate, r (percent per year)", RHO, "\u03c1 = 2%"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2))
    for ax, (key, title, ylab, ref, reflab) in zip(axes.flat, panels):
        _style(ax)
        ax.axvspan(1, 4, color="#f0f0f0", zorder=0)        # years 1-3: Fed still uses old estimate
        ax.axhline(ref, color=GREY, linewidth=1, linestyle=":", zorder=1)
        below = key in ("u", "r")      # put the label on the empty side of the lines
        ax.annotate(reflab, xy=(40, ref), xytext=(-4, -4 if below else 4), textcoords="offset points",
                    ha="right", va="top" if below else "bottom", fontsize=8, color=GREY)
        ax.plot([r["t"] for r in gap_run], [r[key] for r in gap_run], color=BLUE,
                linewidth=2, label="Gap-focused rule (\u03b8\u03c0 = 0.5, \u03b8Y = 1.0)")
        ax.plot([r["t"] for r in infl_run], [r[key] for r in infl_run], color=ORANGE,
                linewidth=2, linestyle=(0, (5, 2)),
                label="Inflation-focused rule (\u03b8\u03c0 = 1.5, \u03b8Y = 0.2)")
        ax.set_title(title, loc="left", fontsize=11, color=INK, fontweight="bold")
        ax.set_xlabel("Year (AI shock in year 1; Fed updates in year 4)", fontsize=9, color=GREY)
        ax.set_ylabel(ylab, fontsize=9, color=GREY)
        ax.set_xlim(0, T_END)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=2, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.985))
    fig.text(0.5, 0.925, "Responses to a 0.5-point AI shock to the natural rate of unemployment (Fed delay N = 4; shaded = years 1\u20133, Fed still uses the old estimate)",
             ha="center", fontsize=10, color=INK)
    fig.text(0.06, 0.01, SOURCE_NOTE, fontsize=7.5, color=GREY, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.075, 1, 0.91))
    out = os.path.join(OUTPUT_DIR, "figure1_responses_N4.png")
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)
    return out


def make_figure2(sens_rows, gap_loss):
    """Figure 2: total loss for each theta_pi in the sensitivity check (N=4)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLUE, INK, GREY = "#257de0", "#191919", "#666666"
    fig, ax = plt.subplots(figsize=(7.5, 5.6))
    _style(ax)
    labels = [f"{r['th_pi']:.1f}" for r in sens_rows]
    vals = [r["loss"] for r in sens_rows]
    bars = ax.bar(labels, vals, width=0.5, color=BLUE)
    for b, v in zip(bars, vals):
        ax.annotate(f"{v:.4f}", xy=(b.get_x() + b.get_width() / 2, v), xytext=(0, 4),
                    textcoords="offset points", ha="center", fontsize=9, color=INK)
    ax.set_ylim(0, max(vals) * 1.25)
    ax.set_xlabel("Inflation weight in the Taylor rule, \u03b8\u03c0  (\u03b8Y = 0.2, delay N = 4)", fontsize=9, color=GREY)
    ax.set_ylabel("Total loss, years 0\u201340 (percent\u00b2)", fontsize=9, color=GREY)
    ax.set_title("Sensitivity of total loss to the inflation weight", loc="left", fontsize=11,
                 color=INK, fontweight="bold")
    ax.text(0.98, 0.95, f"For reference, gap-focused rule (0.5, 1.0): loss = {gap_loss:.4f}\n(off scale, not drawn)",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, color=GREY)
    fig.text(0.02, 0.01, "Source: author's simulation of the DAD-AS model in MODEL.md (Mankiw, Macroeconomics, Ch. 16-17).\n"
             "Loss = sum over years of (inflation \u2212 2)\u00b2 + (output gap)\u00b2, equal weights. The sensitivity range is an assumed check.",
             fontsize=7.5, color=GREY, ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    out = os.path.join(OUTPUT_DIR, "figure2_sensitivity_theta_pi_N4.png")
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)
    return out

# =====================================================================
# MAIN
# =====================================================================

if __name__ == "__main__":
    # ---------------- Baseline ----------------
    base = run()
    print("=" * 78)
    print(f"BASELINE: gap-focused rule (th_pi={THETA_PI}, th_Y={THETA_Y}), "
          f"AI shock={AI_SHOCK}, Fed delay N={N}")
    print("=" * 78)
    print_table(base, set(list(range(0, 11)) + [15, 20, 30, 40]))

    # ---------------- Check 1: zero-shock equilibrium ----------------
    print("\n" + "=" * 78)
    print("CHECK 1: zero-shock equilibrium stays put (AI_SHOCK = 0, no eps, no v)")
    print("=" * 78)
    flat = run(ai_shock=0.0, eps_path={}, v_path={})
    steady = dict(Y=0.0, u=U_N_0, pi=PI_STAR, i=RHO + PI_STAR, r=RHO)
    worst = max(abs(row[k] - steady[k]) for row in flat for k in steady)
    print(f"Expected every year: Y=0, u={U_N_0}, pi={PI_STAR}, i={RHO + PI_STAR}, r={RHO}")
    print(f"Largest deviation from these over years 0..{T_END}: {worst:.3e}")
    print(f"Year {T_END}: Y={flat[-1]['Y']:.6f}, u={flat[-1]['u']:.6f}, "
          f"pi={flat[-1]['pi']:.6f}, i={flat[-1]['i']:.6f}, r={flat[-1]['r']:.6f}")
    print(f"Check 1: {verdict(worst < TOL)}")

    # ---------------- Check 2: Period-1 by hand ----------------
    print("\n" + "=" * 78)
    print("CHECK 2: Period-1 values, step by step (verify on a calculator)")
    print("=" * 78)
    un1, ybar1, ybarF1, eps1, v1 = exogenous(1, AI_SHOCK, N, EPS_PATH, V_PATH)
    pi0 = base[0]["pi"]
    s = BETA / KAPPA
    print(f"Inputs:  pi_0={pi0}, un_1={un1}, Ybar_1={ybar1}, YbarF_1={ybarF1}, "
          f"eps_1={eps1}, v_1={v1}")
    print(f"         alpha={ALPHA}, rho={RHO}, kappa={KAPPA}, beta={BETA}, "
          f"th_pi={THETA_PI}, th_Y={THETA_Y}, pistar={PI_STAR}")
    print(f"Eq (5):  Epi_1 = pi_0 = {pi0}")
    print(f"Slope:   beta/kappa = {s}")
    print(f"Solve (1),(2),(3),(4),(6) for g = Y_1 - Ybar_1:")
    print(f"  numerator   = -alpha*[th_pi*(pi_0+v_1-pistar) + th_Y*(Ybar_1-YbarF_1)] + eps_1")
    print(f"              = -{ALPHA}*[{THETA_PI}*({pi0}+{v1}-{PI_STAR}) + {THETA_Y}*({ybar1}-{ybarF1})] + {eps1}")
    numer = -ALPHA * (THETA_PI * (pi0 + v1 - PI_STAR) + THETA_Y * (ybar1 - ybarF1)) + eps1
    denom = 1 + ALPHA * THETA_PI * s + ALPHA * THETA_Y
    print(f"              = {numer:.6f}")
    print(f"  denominator = 1 + alpha*th_pi*(beta/kappa) + alpha*th_Y = {denom:.6f}")
    print(f"  g = numerator/denominator = {numer / denom:.6f}")
    p1 = base[1]
    g1 = p1["gap"]
    print(f"Then:")
    print(f"  Y_1  = Ybar_1 + g                     = {ybar1} + {g1:.6f} = {p1['Y']:.6f}")
    print(f"  u_1  = un_1 - g/kappa  (eq 3)         = {un1} - {g1:.6f}/{KAPPA} = {p1['u']:.6f}")
    print(f"  pi_1 = Epi_1 - beta*(u_1-un_1) (eq 4) = {pi0} - {BETA}*({p1['u']:.6f}-{un1}) = {p1['pi']:.6f}")
    print(f"  i_1  = pi_1 + rho + th_pi*(pi_1-pistar) + th_Y*(Y_1-YbarF_1)  (eq 6)")
    print(f"       = {p1['pi']:.6f} + {RHO} + {THETA_PI}*({p1['pi']:.6f}-{PI_STAR}) + {THETA_Y}*({p1['Y']:.6f}-{ybarF1})"
          f" = {p1['i']:.6f}")
    print(f"  r_1  = i_1 - pi_1 (eq 2)              = {p1['i']:.6f} - {p1['pi']:.6f} = {p1['r']:.6f}")
    # Independent re-check: plug results back into every equation
    resid = [
        p1["Y"] - ybar1 - (-ALPHA * (p1["r"] - RHO) + eps1),                      # eq 1
        p1["r"] - (p1["i"] - p1["pi"]),                                          # eq 2
        (p1["Y"] - ybar1) - (-KAPPA * (p1["u"] - un1)),                          # eq 3
        p1["pi"] - (pi0 - BETA * (p1["u"] - un1) + v1),                          # eq 4/5
        p1["i"] - (p1["pi"] + RHO + THETA_PI * (p1["pi"] - PI_STAR)
                   + THETA_Y * (p1["Y"] - ybarF1)),                              # eq 6
    ]
    print(f"Residuals of eqs (1),(2),(3),(4),(6) at the solution: "
          + ", ".join(f"{x:.1e}" for x in resid))
    print(f"Check 2: {verdict(max(abs(x) for x in resid) < TOL)} (all five equations hold)")

    # ---------------- Check 3: direction after one small AI shock ----------------
    print("\n" + "=" * 78)
    print(f"CHECK 3: year-1 directions after a small AI shock (un rises {SMALL_SHOCK_SIZE}), "
          f"vs. no shock")
    print("=" * 78)
    shocked = run(ai_shock=SMALL_SHOCK_SIZE)
    ref = flat[1]      # year-1 values with no shock at all
    new = shocked[1]
    # Year 1: true potential falls by KAPPA*shock but the Fed still assumes the old
    # potential, so the Fed sees a bigger gap than exists and sets rates too low.
    expected = {"Y": -1, "gap": +1, "u": +1, "pi": +1, "i": -1, "r": -1}
    why = {"Y": "potential falls (Okun), output falls by less than potential",
           "gap": "Fed's rate cut pushes output above the new, lower potential (eq 1)",
           "u": "un rises by 0.1 and output is above potential, but net u is higher (eq 3)",
           "pi": "output above potential lowers u below un, raising inflation (eq 4)",
           "i": "Fed sees Y - YbarF < 0, so the Taylor rule cuts i (eq 6)",
           "r": "i falls while pi rises, so r falls (eq 2)"}
    all_ok = True
    for k in ["Y", "gap", "u", "pi", "i", "r"]:
        diff = new[k] - ref[k]
        sign = (diff > TOL) - (diff < -TOL)
        ok = sign == expected[k]
        all_ok &= ok
        arrow = "up" if sign > 0 else ("down" if sign < 0 else "no change")
        want = "up" if expected[k] > 0 else "down"
        print(f"  {k:>3}: {ref[k]:.6f} -> {new[k]:.6f}  ({arrow}; expected {want})  "
              f"[{verdict(ok)}]  {why[k]}")
    print(f"Check 3: {verdict(all_ok)}")

    # =================================================================
    # SECTION 2: MODEL.md scenarios, Table 1, sensitivity, saved outputs
    # =================================================================
    print("\n" + "=" * 78)
    print("SCENARIOS (MODEL.md): same 0.5-point AI shock; only the rule and delay N change")
    print("=" * 78)
    runs, paths_rows, table_rows = {}, [], []
    for sid, label, th_pi, th_y, n_delay in SCENARIOS:
        runs[sid] = run(th_pi=th_pi, th_y=th_y, n_delay=n_delay)
        m = table1_metrics(runs[sid])
        table_rows.append((sid, label, th_pi, th_y, n_delay, m))
        for r in runs[sid]:
            paths_rows.append([sid, label, th_pi, th_y, n_delay, r["t"], r["Y"], r["gap"],
                               r["u"], r["pi"], r["i"], r["r"]])

    print("TABLE 1")
    print(f"{'run':<38}{'loss':>9}{'peak pi':>10}{'output lost':>13}{'back within 0.1':>17}")
    for sid, label, th_pi, th_y, n_delay, m in table_rows:
        back = "not by yr %d" % T_END if m["back_year"] is None else str(m["back_year"])
        print(f"{label:<38}{m['loss']:>9.4f}{m['peak_pi']:>10.4f}{m['out_lost']:>13.4f}{back:>17}")
    print("  output lost = sum of negative output gaps (percent-years, shown positive)")
    print(f"  'back within 0.1' = first year from which |pi - {PI_STAR}| <= {RETURN_BAND} for every later year;"
          " 0 = never left the band")

    print("\nSENSITIVITY: inflation weight theta_pi (theta_Y = %.1f, N = %d)" % (SENS_THETA_Y, SENS_N))
    print(f"{'theta_pi':>9}{'loss':>10}{'peak pi':>10}{'output lost':>13}{'back within 0.1':>17}")
    sens_rows = []
    for th in SENS_THETA_PI:
        m = table1_metrics(run(th_pi=th, th_y=SENS_THETA_Y, n_delay=SENS_N))
        sens_rows.append(dict(th_pi=th, **m))
        back = "not by yr %d" % T_END if m["back_year"] is None else str(m["back_year"])
        print(f"{th:>9.1f}{m['loss']:>10.4f}{m['peak_pi']:>10.4f}{m['out_lost']:>13.4f}{back:>17}")
    gap_m = table_rows[0][5]
    print(f"{'gap rule':>9}{gap_m['loss']:>10.4f}{gap_m['peak_pi']:>10.4f}{gap_m['out_lost']:>13.4f}"
          f"  (0.5, 1.0) for comparison")

    files = [
        save_csv("scenario_paths.csv",
                 ["scenario_id", "scenario", "theta_pi", "theta_Y", "N", "year", "Y", "output_gap",
                  "u", "pi", "i", "r"], paths_rows),
        save_csv("table1.csv",
                 ["scenario_id", "scenario", "theta_pi", "theta_Y", "N", "total_loss", "peak_inflation",
                  "output_lost_percent_years", "year_inflation_stays_within_0.1"],
                 [[a, b, c, d, e, m["loss"], m["peak_pi"], m["out_lost"], m["back_year"]]
                  for a, b, c, d, e, m in table_rows]),
        save_csv("sensitivity_theta_pi_N4.csv",
                 ["theta_pi", "theta_Y", "N", "total_loss", "peak_inflation",
                  "output_lost_percent_years", "year_inflation_stays_within_0.1"],
                 [[r["th_pi"], SENS_THETA_Y, SENS_N, r["loss"], r["peak_pi"], r["out_lost"], r["back_year"]]
                  for r in sens_rows]),
    ]
    try:
        files.append(make_figure1(runs))
        files.append(make_figure2(sens_rows, gap_m["loss"]))
    except ModuleNotFoundError:
        print("matplotlib not installed: skipped PNG charts (pip3 install matplotlib)")
    print("\nSaved:")
    for f in files:
        print("  " + f)
