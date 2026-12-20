"""Numerical diagnostic for the auxiliary envelope. The contraction estimate excludes roundoff.

Numerically checks the two-phase auxiliary game bound
    Psi_{d, c}(s) <= (c + 1) * v_lambda(s) + d * delta
for d = 0, 1, ..., D_max, where d_rel(lambda) = 1 / (c + 1) and
delta = (lambda / (1 - lambda)) * (c + 1), across four multi-state games
with hardcoded reachability values v*:
  1. Binary 2-level Purgatory (2, 2) [v* = (1, 1), alpha = 1/4]
  2. General 2-state stochastic value-one game [v* = (1, 1)]
  3. Decoupling game G_eq^(2) [v* = (1/2, 1/2), alpha = 1/2]
  4. Asymmetric 3-state game with a zero-value trap [v* = (1/3, 2/3, 0)]
"""

import sympy as sp


def _check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def solve_2x2_val(M):
    """Value of a 2x2 zero-sum matrix game (exact over exact inputs, float over Floats)."""
    a, b = M[0][0], M[0][1]
    c, d = M[1][0], M[1][1]
    row_mins = [min(a, b), min(c, d)]
    col_maxs = [max(a, c), max(b, d)]
    if max(row_mins) >= min(col_maxs):
        return max(row_mins)
    return (a * d - b * c) / (a - b - c + d)


def verify_game(name, N, transitions, v_star, lambdas, D_max=20, dps=40, max_iter=30000):
    tol = sp.Float("1e-30", dps)
    step_tol = sp.Float("1e-35", dps)
    err_tol = sp.Float("1e-30", dps)
    print(f"=== {name} ===")
    for lam_str in lambdas:
        lam = sp.Float(lam_str, dps)
        v = [sp.Float(vs, dps) * (1 - lam) for vs in v_star]
        converged = False
        iters = 0
        max_diff = sp.Float("inf")
        for it in range(1, max_iter + 1):
            iters = it
            v_new = []
            max_diff = sp.Float(0, dps)
            for s in range(N):
                M = [[sp.Float(0, dps), sp.Float(0, dps)],
                     [sp.Float(0, dps), sp.Float(0, dps)]]
                for i in range(2):
                    for j in range(2):
                        val = sp.Float(0, dps)
                        for p, ns in transitions[s][i][j]:
                            if ns == "W":
                                val += p
                            elif ns != "L":
                                val += p * v[ns]
                        M[i][j] = (1 - lam) * val
                nv = solve_2x2_val(M)
                max_diff = max(max_diff, abs(nv - v[s]))
                v_new.append(nv)
            v = v_new
            if max_diff < step_tol:
                converged = True
                break

        err_bound = (1 - lam) / lam * max_diff
        if not converged or err_bound > err_tol:
            raise RuntimeError(
                f"UNVERIFIED ({name}, lam={lam_str}): value iteration did not converge "
                f"in {iters} iters (max_diff={float(max_diff):.3e}, "
                f"contraction estimate={float(err_bound):.3e} > {float(err_tol):.1e})"
            )

        for s in range(N):
            if v_star[s] == 0:
                _check(
                    abs(v[s]) <= tol,
                    f"Zero-value state s={s} has non-zero v_lambda={v[s]}",
                )

        pos_states = [s for s in range(N) if v_star[s] > 0]
        _check(len(pos_states) > 0, f"No positive-value states in {name}")
        d_rel_map = {
            s: (sp.Float(v_star[s], dps) - v[s]) / sp.Float(v_star[s], dps)
            for s in pos_states
        }
        s_star = max(pos_states, key=lambda s: d_rel_map[s])
        d_rel = d_rel_map[s_star]
        _check(d_rel >= lam - tol, f"Expected d_rel >= lam, got {d_rel} < {lam}")

        c = (1 - d_rel) / d_rel
        delta = (lam / (1 - lam)) * (c + 1)
        V = [(c + 1) * v[s] for s in range(N)]

        # Base case d = 0: Psi_{0, c}(s) = c * v*(s) <= V(s), with equality at s*
        for s in range(N):
            _check(V[s] >= c * sp.Float(v_star[s], dps) - tol, f"Base bound failed at s={s}")
        _check(
            abs(V[s_star] - c * sp.Float(v_star[s_star], dps)) < tol,
            f"Base equality failed at s*={s_star}",
        )

        # Backward induction for Psi_{d, c}
        Psi = [c * sp.Float(v_star[s], dps) for s in range(N)]
        for d in range(1, D_max + 1):
            Psi_new = []
            for s in range(N):
                M = [[sp.Float(0, dps), sp.Float(0, dps)],
                     [sp.Float(0, dps), sp.Float(0, dps)]]
                for i in range(2):
                    for j in range(2):
                        val = sp.Float(0, dps)
                        for p, ns in transitions[s][i][j]:
                            if ns == "W":
                                val += p * (c + 1)
                            elif ns != "L":
                                val += p * Psi[ns]
                        M[i][j] = val
                Psi_new.append(solve_2x2_val(M))
            Psi = Psi_new
            for s in range(N):
                if v_star[s] == 0:
                    _check(abs(Psi[s]) <= tol, f"Zero-value state s={s} has Psi[{s}]={Psi[s]} at d={d}")
                bound = V[s] + d * delta
                _check(
                    Psi[s] <= bound + tol,
                    f"Envelope violated at d={d}, s={s}: {Psi[s]} > {bound}",
                )

        gap = Psi[s_star] - c * sp.Float(v_star[s_star], dps)
        print(
            f"  lam={lam_str}: iters={iters}, contraction_est={float(err_bound):.2e}, "
            f"d_rel={float(d_rel):.6f}, c={float(c):.2f}, "
            f"s*={s_star}, Psi_{D_max}(s*)-c*v*(s*)={float(gap):.6f} "
            f"<= {D_max}*delta={float(D_max * delta):.6f} [PASS]"
        )


def main():
    # 1. Binary 2-level Purgatory (2, 2): v* = (1, 1)
    purg22 = [
        [[[(1, 1)], [(1, 0)]], [[(1, "L")], [(1, 1)]]],
        [[[(1, "W")], [(1, 0)]], [[(1, "L")], [(1, "W")]]],
    ]
    verify_game("Binary Purgatory (2, 2)", 2, purg22, [1, 1], ["1e-2", "1e-4"])

    # 2. General 2-state stochastic value-one game
    stoch_v1 = [
        [
            [[(sp.Rational(1, 2), 1), (sp.Rational(1, 2), 0)], [(1, 0)]],
            [[(sp.Rational(1, 3), "L"), (sp.Rational(2, 3), 0)], [(sp.Rational(1, 2), 1), (sp.Rational(1, 2), "W")]],
        ],
        [
            [[(sp.Rational(1, 2), "W"), (sp.Rational(1, 2), 0)], [(1, 0)]],
            [[(sp.Rational(1, 2), "L"), (sp.Rational(1, 2), 1)], [(1, "W")]],
        ],
    ]
    verify_game("2-state stochastic value-one game", 2, stoch_v1, [1, 1], ["1e-2", "1e-3"])

    # 3. Decoupling game G_eq^(2): v* = (1/2, 1/2)
    geq2 = [
        [[[(sp.Rational(1, 2), "W"), (sp.Rational(1, 2), "L")], [(1, 0)]],
         [[(1, "L")], [(1, 1)]]],
        [[[(sp.Rational(1, 2), "W"), (sp.Rational(1, 2), "L")], [(1, 0)]],
         [[(1, "L")], [(1, "W")]]],
    ]
    verify_game(
        "Decoupling game G_eq^(2) (v*=1/2, 1/2)",
        2,
        geq2,
        [sp.Rational(1, 2), sp.Rational(1, 2)],
        ["1e-2", "1e-4"],
    )

    # 4. Asymmetric 3-state game with a zero-value trap: v* = (1/3, 2/3, 0)
    asym = [
        [[[(sp.Rational(1, 3), "W"), (sp.Rational(2, 3), "L")], [(1, 0)]],
         [[(1, 2)], [(1, 1)]]],
        [[[(sp.Rational(2, 3), "W"), (sp.Rational(1, 3), "L")], [(1, 1)]],
         [[(1, 2)], [(1, "W")]]],
        [[[(1, 2)], [(1, 2)]],
         [[(1, 2)], [(1, "L")]]],
    ]
    verify_game(
        "Asymmetric 3-state game with zero-value trap (v*=1/3, 2/3, 0)",
        3,
        asym,
        [sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(0)],
        ["1e-2", "1e-4"],
    )

    print("Auxiliary envelope diagnostics passed (floating point only).")


if __name__ == "__main__":
    main()
