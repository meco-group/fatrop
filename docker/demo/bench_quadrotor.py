"""Ipopt (MUMPS) vs Fatrop on the CasADi quadrotor point-to-point OCP.

Runs the upstream example examples/casadi/quadrotor_example.py unchanged (it solves the
problem once with Ipopt and once with Fatrop through CasADi Opti), then re-solves the same
problem DEMO_REPEATS times with each solver (printing disabled) and reports iterations,
wall time and objective. Writes bench_quadrotor.json and the example's trajectory plot to
the directory given as first argument.
"""
import json
import os
import runpy
import statistics
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def solve(opti, J, name, opts, repeats):
    opti.solver(name, opts)
    times, iters, objs, ok = [], [], [], []
    for _ in range(repeats):
        t0 = time.perf_counter()
        try:
            sol = opti.solve()
            stats = sol.stats()
            obj = float(sol.value(J))
        except RuntimeError:
            stats = opti.stats()
            obj = float("nan")
        times.append(time.perf_counter() - t0)
        iters.append(int(stats.get("iter_count", -1)))
        objs.append(obj)
        ok.append(bool(stats.get("success", False)))
    return {
        "solver": name,
        "success": all(ok),
        "iterations": iters[-1],
        "objective": objs[-1],
        "wall_ms_median": 1e3 * statistics.median(times),
        "wall_ms_min": 1e3 * min(times),
    }


def main():
    example = sys.argv[1]
    out_dir = sys.argv[2]
    repeats = int(os.environ.get("DEMO_REPEATS", "10"))

    plt.show = lambda *a, **k: plt.savefig(os.path.join(out_dir, "quadrotor_trajectory.png"))
    g = runpy.run_path(example, run_name="__main__")
    opti, J = g["opti"], g["J"]
    nx, nu, ng, K = g["nx"], g["nu"], g["ng"], g["K"]

    ipopt = solve(opti, J, "ipopt",
                  {"ipopt.print_level": 0, "print_time": False, "ipopt.sb": "yes"}, repeats)
    fatrop = solve(opti, J, "fatrop",
                   {"structure_detection": "manual", "nx": nx, "nu": nu, "ng": ng, "N": K - 1,
                    "expand": True, "fatrop.mu_init": 1e-1, "fatrop.print_level": 0,
                    "print_time": False}, repeats)
    res = {"problem": "quadrotor p2p (examples/casadi/quadrotor_example.py)", "K": K,
           "repeats": repeats, "ipopt_mumps": ipopt, "fatrop": fatrop}
    with open(os.path.join(out_dir, "bench_quadrotor.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)

    print("\n[bench] quadrotor p2p, K=%d, %d repeats (wall time incl. CasADi overhead)" % (K, repeats))
    print("[bench] %-12s %8s %8s %14s %12s" % ("solver", "success", "iter", "objective", "median ms"))
    for r in (ipopt, fatrop):
        print("[bench] %-12s %8s %8d %14.6f %12.2f" % (r["solver"], r["success"], r["iterations"],
                                                        r["objective"], r["wall_ms_median"]))
    speedup = ipopt["wall_ms_median"] / fatrop["wall_ms_median"]
    rel = abs(ipopt["objective"] - fatrop["objective"]) / max(1.0, abs(ipopt["objective"]))
    print("[bench] Fatrop speed-up over Ipopt(MUMPS): %.1fx; objective rel. diff %.2e" % (speedup, rel))
    passed = ipopt["success"] and fatrop["success"] and rel < 1e-4
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
