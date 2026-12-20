"""Mixed symbolic-numerical and exact arithmetic checks for the half-value family.

Verifies:
1. Symbolic discounted value polynomial, exact root count in (0, 1/2), and
   35-digit numerical (nroots) checks of monotonicity d_N < ... < d_1 and
   two-sided squeezing bounds for d(lambda) = Theta(lambda^{1/N}).
2. Exact Fraction bias-span certificate construction (live + terminal states)
   for H(eps) = Theta(eps^{-N}).
3. Exact Fraction two-phase Bellman DP bounds and finite-horizon regret for
   T(eps) = Theta(eps^{-N}) across all live states.

Run with Python 3 and SymPy.
"""
from fractions import Fraction as F
import math
import sympy as S


def check_discounted_squeezing(N, lam_vals):
    """Verify symbolic recurrence, exact root uniqueness, and 35-digit squeezing of d(lambda)."""
    d1 = S.Symbol("d1", positive=True)
    checked = 0
    squeezing_checked = 0
    for lv in lam_vals:
        d = [None] * (N + 1)
        d[N] = (d1 + lv) / (2 * (1 + d1))
        for j in range(N - 1, 0, -1):
            d[j] = S.together((d1 + lv / 2 - lv * d[j + 1]) / (1 + 2 * (d1 - d[j + 1])))
        num, _ = S.fraction(S.together(d[1] - d1))
        poly = S.Poly(S.expand(num), d1)
        if poly.count_roots(0, S.Rational(1, 2)) != 1:
            raise ValueError(f"Expected exactly 1 exact real root in (0, 1/2) for N={N}, lam={lv}")
        roots = [r for r in poly.nroots(n=35) if r.is_real and 0 < r < S.Rational(1, 2)]
        if len(roots) != 1:
            raise ValueError(f"Expected unique numerical root in (0, 1/2) for N={N}, lam={lv}")
        r1 = roots[0]
        dj = [None] * (N + 1)
        dj[N] = (r1 + lv) / (2 * (1 + r1))
        for j in range(N - 1, 0, -1):
            dj[j] = (r1 + lv / 2 - lv * dj[j + 1]) / (1 + 2 * (r1 - dj[j + 1]))
        if abs(dj[1] - r1) > S.Float("1e-30", 35):
            raise ValueError(f"Recurrence residual too large for N={N}, lam={lv}: {abs(dj[1] - r1)}")
        for j in range(1, N):
            if not (0 < dj[j + 1] < dj[j] < S.Rational(1, 2)):
                raise ValueError(f"Monotonicity failed for N={N}, lam={lv}, j={j}")
        if r1 <= S.Rational(1, 8):
            for j in range(2, N + 1):
                delta_j = r1 - dj[j]
                lb = S.Rational(4, 27) * (r1 ** (N - j + 1))
                ub = (2 ** (N - j)) * (r1 ** (N - j + 1))
                if not (lb <= delta_j < ub):
                    raise ValueError(f"Squeezing failed for N={N}, lam={lv}, j={j}")
            if not (S.Rational(3, 2 ** (N + 2)) * lv < r1 ** N <= S.Rational(27, 16) * lv):
                raise ValueError(f"Power bound failed for N={N}, lam={lv}")
            squeezing_checked += 1
        checked += 1
    return checked, squeezing_checked


def check_certificate_and_dp(N, eps):
    """Verify exact H(eps) certificate inequalities and two-phase DP for T(eps)."""
    p = 2 * eps
    # Exact expected hitting times B_j (to win) and D_j (to s_N) under all-R
    B = [F(0)] * N
    B[0] = sum((1 / p) ** j for j in range(1, N + 1))
    for j in range(N - 1, 0, -1):
        B[j] = 1 + (1 - p) * B[0] + (p * B[j + 1] if j + 1 < N else F(0))
    if B[N - 1] != (1 / p) ** N:
        raise ValueError(f"B_N != p^-N for N={N}, eps={eps}")

    D = [F(0)] * N
    D[0] = sum((1 / p) ** j for j in range(1, N))
    for j in range(N - 2, 0, -1):
        D[j] = 1 + (1 - p) * D[0] + p * D[j + 1]
    for j in range(N):
        if B[j] != B[N - 1] + D[j]:
            raise ValueError(f"Identity B_j = B_N + D_j failed at j={j}")

    # Verify exact certificate for sigma = (x, y) with p_j = 2*eps and y = (L,...,L)
    # States: 0..N-1 live, N=win, N+1=lose
    g1m = [F(1, 2) - eps] * N + [F(1), F(0)]
    h1m = [-(F(1, 2) - eps)] * N + [F(0), F(0)]
    g1p = [F(1, 2)] * N + [F(1), F(0)]
    h1p = [-F(1, 2)] * N + [F(0), F(0)]

    g2m = [-(F(1, 2) - eps)] * N + [F(-1), F(0)]
    h2m = [F(1, 2) - eps] * N + [F(0), F(0)]
    g2p = [-(F(1, 2) - eps)] * N + [F(-1), F(0)]
    h2p = [(F(1, 2) - eps) * B[j] for j in range(N)] + [F(0), F(0)]

    for j in range(N):
        # Compliance under y=L: prob (1/2 - eps) to win, (1/2 + eps) to lose
        p_win = F(1, 2) - eps
        p_lose = F(1, 2) + eps
        if p_win * g1m[N] + p_lose * g1m[N + 1] != g1m[j]:
            raise ValueError("Compliance gain P g1^- = g1^- failed")
        if 0 + p_win * h1m[N] + p_lose * h1m[N + 1] != g1m[j] + h1m[j]:
            raise ValueError("Compliance bias r1 + P h1^- = g1^- + h1^- failed")
        if p_win * g2m[N] + p_lose * g2m[N + 1] != g2m[j]:
            raise ValueError("Compliance gain P g2^- = g2^- failed")
        if 0 + p_win * h2m[N] + p_lose * h2m[N + 1] != g2m[j] + h2m[j]:
            raise ValueError("Compliance bias r2 + P h2^- = g2^- + h2^- failed")
        # Maximizer deviations against y=L: T -> (1/2 win, 1/2 lose), B -> lose
        for pw, pl in [(F(1, 2), F(1, 2)), (F(0), F(1))]:
            if pw * g1p[N] + pl * g1p[N + 1] > g1p[j]:
                raise ValueError("Maximizer deviation gain failed")
            if pw * h1p[N] + pl * h1p[N + 1] > g1p[j] + h1p[j]:
                raise ValueError("Maximizer deviation bias failed")
        # Minimizer deviations against x: L -> (p_win win, p_lose lose), R -> ((1-p) s_1, p s_{j+1})
        if p_win * g2p[N] + p_lose * g2p[N + 1] > g2p[j]:
            raise ValueError("Minimizer L gain failed")
        if p_win * h2p[N] + p_lose * h2p[N + 1] > g2p[j] + h2p[j]:
            raise ValueError("Minimizer L bias failed")
        nxt_idx = N if j == N - 1 else j + 1
        if (1 - p) * g2p[0] + p * g2p[nxt_idx] > g2p[j]:
            raise ValueError("Minimizer R gain failed")
        if (1 - p) * h2p[0] + p * h2p[nxt_idx] != g2p[j] + h2p[j]:
            raise ValueError("Minimizer R bias equality failed")
        if not (0 <= g1p[j] - g1m[j] <= eps and 0 <= g2p[j] - g2m[j] <= eps):
            raise ValueError("Gain discrepancy exceeded eps")

    # Terminal states: win (N, r1=1, r2=-1) and lose (N+1, r1=0, r2=0)
    for idx, r1, r2 in [(N, F(1), F(-1)), (N + 1, F(0), F(0))]:
        if r1 + h1m[idx] != g1m[idx] + h1m[idx] or r1 + h1p[idx] > g1p[idx] + h1p[idx]:
            raise ValueError(f"Terminal Player 1 bias failed at idx={idx}")
        if r2 + h2m[idx] != g2m[idx] + h2m[idx] or r2 + h2p[idx] > g2p[idx] + h2p[idx]:
            raise ValueError(f"Terminal Player 2 bias failed at idx={idx}")
        if not (0 <= g1p[idx] - g1m[idx] <= eps and 0 <= g2p[idx] - g2m[idx] <= eps):
            raise ValueError(f"Terminal gain discrepancy exceeded eps at idx={idx}")

    # Verify exact two-phase finite-horizon DP up to k_thresh + 20
    m_star = int((B[N - 1] - 1) / (F(1, 2) + eps))
    C = 2 + (F(1, 2) + eps) * D[0]
    k_thresh = math.ceil(2 * B[0] + 1 / eps)
    if k_thresh < m_star:
        raise ValueError("k_thresh < m_star")

    W = [F(0)] * N
    horizons = k_thresh + 20
    for m in range(1, horizons + 1):
        WL = (F(1, 2) - eps) * (m - 1)
        new_W = []
        for j in range(N):
            nxt = F(m - 1) if j == N - 1 else W[j + 1]
            WR = (1 - p) * W[0] + p * nxt
            new_W.append(min(WL, WR))
        W = new_W
        if m <= m_star:
            for j in range(N):
                if W[j] < m - B[j]:
                    raise ValueError(f"Phase 1 lower bound failed at m={m}, j={j}")
        if m >= m_star:
            for j in range(N):
                if W[j] < (F(1, 2) - eps) * (m - 1 - D[j]) - C:
                    raise ValueError(f"Phase 2 lower bound failed at m={m}, j={j}")
        if m >= k_thresh:
            for j in range(N):
                if WL - W[j] > eps * m:
                    raise ValueError(f"Regret bound failed at m={m}, j={j}")
    return horizons * N


if __name__ == "__main__":
    lam_grid = [S.Rational(1, 10 ** 4), S.Rational(1, 10 ** 6), S.Rational(1, 10 ** 9)]
    poly_results = [check_discounted_squeezing(N, lam_grid) for N in [2, 3, 4, 5]]
    poly_checks = sum(c for c, _ in poly_results)
    squeezing_checks = sum(s for _, s in poly_results)
    if squeezing_checks != poly_checks:
        raise ValueError(f"Only {squeezing_checks}/{poly_checks} cases entered r1 <= 1/8 squeezing regime")
    dp_cases = [
        (1, F(1, 8)), (1, F(1, 20)),
        (2, F(1, 8)), (2, F(1, 16)),
        (3, F(1, 8)), (3, F(1, 12)),
        (4, F(1, 8)),
    ]
    dp_comparisons = sum(check_certificate_and_dp(N, e) for N, e in dp_cases)
    print(
        f"PASS: {poly_checks} symbolic-polynomial + 35-digit nroots checks "
        f"({squeezing_checks}/{poly_checks} in r1<=1/8 squeezing regime, N=2..5), "
        f"{len(dp_cases)} exact Fraction certificate & two-phase DP parameter sets, "
        f"{dp_comparisons} state-horizon DP verifications"
    )
