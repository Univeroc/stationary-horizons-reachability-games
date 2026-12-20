# Sharp Equilibrium-Horizon and Bias-Span Exponents in Concurrent Reachability Games

**Fengpengyu Chen · Revised preprint v2.0 · 20 December 2026**

[Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Checks](verification/README.md) · [Zenodo v2.0](https://doi.org/10.5281/zenodo.25441822) · [Zenodo version history](https://doi.org/10.5281/zenodo.25418650)

How soon can one pair of strategies meet both players' incentive constraints at every later horizon, from every initial state? A deviation can depend on the horizon and on the full history. The pair has no prescribed target payoff.

## Results

Consider a fixed finite two-player zero-sum concurrent reachability game with a positive live value. Write $d(\lambda)=\Theta(\lambda^\alpha)$ for the maximum discounted value deficit. For $0<\alpha<1$ the results are as follows.

* Every history-dependent pair needs a common horizon of at least order $\varepsilon^{-1/\alpha}$. A stationary pair suffices within a logarithmic factor. Stationary, finite-memory, date-and-state and unrestricted pairs therefore have the same logarithmic exponent.
* If every live state has value one, the stationary bound matches the lower bound in order. Optimal bias-span cost has order $\varepsilon^{1-1/\alpha}$. A heterogeneous Purgatory family attains sharp action-count exponents.
* In a family with $N$ live states of value one half, optimal bias-span cost and the stationary horizon both have order $\varepsilon^{-N}$. Converting the span bound to a horizon by the telescoping estimate costs one extra power of $1/\varepsilon$.

The paper treats the endpoint $\alpha=1$ separately. No general matching lower bound is asserted at that endpoint.

## Reproduction and versions

Run `tectonic main.tex` inside `paper/`. The bibliography is embedded. See [instructions](verification/README.md) and [reference output](verification/results.txt) for five checks. The finite tests and numerical diagnostics supplement the proofs.

Version 2 extends the [original value-one preprint](https://doi.org/10.5281/zenodo.25418651) ([source at v1.0](https://github.com/Univeroc/stationary-horizons-reachability-games/tree/v1.0)). The [companion paper](https://doi.org/10.5281/zenodo.25418640) develops the certificate framework. This manuscript is a preprint.
