# Sharp Horizon and Bias-Span Exponents in Value-One Reachability Games

**Preprint v1 · 19 December 2026** · [Read the paper](paper/main.pdf) · [LaTeX source](paper/main.tex)

How soon can a single stationary strategy pair satisfy both players’ incentive constraints at every later horizon, from every initial state? The pair may be chosen jointly. Deviations can use the entire history and the horizon.

## Results

The model is a finite two-player zero-sum concurrent reachability game. Every live state has value one. The transition date pays zero and winning pays one on each subsequent date.

For a fixed game, let $d(\lambda)=\Theta(\lambda^\alpha)$ be the largest discounted value deficit over live states. Theorem 1 relates its exponent to three quantities.

| Quantity | Order as $e$ tends to zero |
| --- | --- |
| Optimal worst-case absorption time under failure budget $e$ | $\Theta(e^{1-1/\alpha})$ |
| Infimal bias-span cost at tolerance $e$ | $\Theta(e^{1-1/\alpha})$ |
| Least common stationary equilibrium horizon for $0<\alpha<1$ | $\Theta(e^{-1/\alpha})$ |

At $\alpha=1$ the horizon bound is $O(1/e)$ and the horizon may be constant. The lower bound concerns stationary pairs. Corollary 2 gives sharp action-count exponents using a heterogeneous Purgatory family. Equation (4) computes the worst expected duration for a specified stationary maximizer with positive mass on the largest action at every level.

Section 4 of the [companion preprint](https://github.com/Univeroc/multistate-exit-games-certificates/blob/0d6b3666bf42f1c9e1400be044c83cacc754a145/paper/main.pdf) supplies the certificate framework. Its non-zero-sum example is outside the model of this paper.

## Reproduction

The bibliography is embedded in the source. To build the PDF, run `tectonic main.tex` inside `paper/`. From the repository root, run the checks with Python 3.11 and assertions enabled. Only the last script needs SymPy.

```sh
python verification/check_duration.py
python verification/check_certificate.py
python -m pip install sympy==1.14.0
python verification/check_reachability.py
```

| Check | Expected coverage |
| --- | --- |
| Duration | 3,615 stationary policies and all opposing action rows. For the example with action counts (2,1,3), the delays are 390, 362 and 361. |
| Certificate | 21 parameter sets, 108 action rows, 1,632 state-horizon comparisons |
| Reachability | 26 game-tolerance combinations, 256 pure stationary responses, 512 discount checks |

These finite exact-arithmetic checks supplement the analytic arguments. They do not establish the asymptotic results by enumeration. This version has not undergone peer review.
