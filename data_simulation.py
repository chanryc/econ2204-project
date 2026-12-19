"""
data_simulation.py -- run the MODEL.md simulation starting from a FRED natural-rate estimate.

What it does
  1. Reads data/UNRATECTMLR.csv (FRED: FOMC longer-run unemployment rate, central
     tendency midpoint; units = percent, so no unit conversion is needed).
  2. Averages all observations dated YEAR (default 2026) -> X, with NO rounding
     (4.15 stays 4.15).  Pass --decimals 1 to round half-up (4.15 -> 4.2).
  3. Sets u^n_0 = u^_n_0 = u_0 = X (steady state: unemployment at the natural rate).
     Everything else (parameters, pi*=2, rho=2, AI shock, delay N, Taylor weights)
     is taken unchanged from simulation.py.
  4. Runs the baseline and writes output/data_results.csv.

simulation.py is only imported, never modified, and this script never writes to any
file except the output path below.

Run:  python3 data_simulation.py
      python3 data_simulation.py --csv data/UNRATECTMLR.csv --year 2026
"""
import argparse
import csv
import os
import sys
from decimal import Decimal, ROUND_HALF_UP

import simulation as sim

HERE = os.path.dirname(os.path.abspath(__file__))


def load_year_average(path, year):
    """Return (average, [(date, value), ...]) for rows of the FRED CSV in `year`."""
    rows = []
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)                       # FRED: observation_date, SERIES_ID
        for date, value in reader:
            if date.startswith(str(year)) and value.strip() not in ("", "."):
                rows.append((date, float(value)))   # FRED uses "." for missing
    if not rows:
        sys.exit(f"No {year} observations in {path} (header: {header}). "
                 f"Not substituting another year; check the file or pass --year.")
    return sum(v for _, v in rows) / len(rows), rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=os.path.join(HERE, "data", "UNRATECTMLR.csv"))
    ap.add_argument("--year", type=int, default=2026)
    ap.add_argument("--decimals", type=int, default=None,
                    help="optional: round the FRED average to this many decimals (default: no rounding)")
    ap.add_argument("--out", default=os.path.join(HERE, "output", "data_results.csv"))
    args = ap.parse_args()

    raw, used = load_year_average(args.csv, args.year)
    if args.decimals is None:
        x = round(raw, 10)          # no rounding (10 places only removes float noise)
    else:                           # optional half-up rounding, e.g. 4.15 -> 4.2
        x = float(Decimal(repr(round(raw, 10))).quantize(Decimal(1).scaleb(-args.decimals),
                                                        rounding=ROUND_HALF_UP))
    print(f"UNRATECTMLR {args.year}: {len(used)} observation(s): "
          + ", ".join(f"{d}={v}" for d, v in used))
    print(f"Average of {args.year} observations = {raw:.4f}; "
          + ("no rounding applied" if args.decimals is None else f"rounded to {args.decimals} decimal(s)")
          + f" -> X = {x} percent (MODEL.md teaching value: {sim.U_N_0})")

    # Only these two inputs change; sim.exogenous() and sim.run() read them at call time.
    sim.U_N_0 = x      # u^n_0 and (via the shock path) the Fed's u^_n_0
    sim.U_0 = x        # u_0 = u^n_0 (steady state)

    # Steady-state check at the new X (no shock): nothing should move.
    flat = sim.run(ai_shock=0.0)
    worst = max(abs(r["gap"]) + abs(r["u"] - x) + abs(r["pi"] - sim.PI_STAR)
                + abs(r["r"] - sim.RHO) for r in flat)
    print(f"Zero-shock steady-state check at X: largest deviation {worst:.2e} "
          f"[{'PASS' if worst < sim.TOL else 'FAIL'}]")

    path = sim.run()
    sim.print_table(path, set(range(0, 9)) | {10, 20, 40})

    if os.path.abspath(args.out) == os.path.join(HERE, "output", "baseline.csv"):
        sys.exit("Refusing to write to a baseline file.")
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    cols = ["t", "Y", "gap", "u", "pi", "Epi", "i", "r", "ybar", "ybarF"]
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["year", "Y", "output_gap", "u", "pi", "Epi", "i", "r",
                    "Ybar_true", "Ybar_fed", "u_n_true", "u_n_fed", "X_start_natural_rate", "UNRATECTMLR_2026_average"])
        for r in path:
            t = r["t"]
            un = x + (sim.AI_SHOCK if t >= 1 else 0.0)
            unF = x + (sim.AI_SHOCK if t >= sim.N else 0.0)
            w.writerow([r[c] for c in cols] + [un, unF, x, raw])
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
