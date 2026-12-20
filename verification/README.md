# Supplementary checks

Sharp Equilibrium-Horizon and Bias-Span Exponents in Concurrent Reachability Games · Fengpengyu Chen

The manuscript is self-contained. These programs test selected inputs. No finite run establishes an asymptotic theorem. The reference run in results.txt used CPython 3.11.1 and SymPy 1.14.0, in normal mode with assertions enabled. In this folder use

    python -m pip install sympy==1.14.0
    python check_certificate.py
    python check_decoupling.py
    python check_duration.py
    python check_multistate_hist.py
    python check_reachability.py

* check_certificate.py tests both players' inequalities and finite-horizon response values with rational arithmetic.
* check_decoupling.py checks polynomial root counts symbolically and evaluates selected roots numerically at 35 digits. Certificate and two-phase dynamic programming tests use exact fractions.
* check_duration.py checks the heterogeneous Purgatory duration formula and action inequalities on a finite list of policies.
* check_multistate_hist.py evaluates the auxiliary envelope for four games with supplied limiting values. This is a floating-point diagnostic. Its contraction estimate assumes exact arithmetic and excludes rounding errors.
* check_reachability.py checks a finite sample of Purgatory games, response policies and discounts using exact arithmetic.

To rebuild the article, run 'tectonic main.tex' in paper. The bibliography is embedded. The PDF is the revised preprint, with the author identified.
