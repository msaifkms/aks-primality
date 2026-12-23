# AKS Primality Test: Implementation and Experiments

Code for my EECS 4171 (Advanced Algorithms, York University, Fall 2026) project report,
*Deterministic Primality Testing in Polynomial Time: The AKS Algorithm, Its Analysis,
and an Experimental Comparison with Miller–Rabin*.

It implements the AKS algorithm (Agrawal, Kayal and Saxena, "PRIMES is in P",
*Annals of Mathematics* 160, 2004) and a Miller–Rabin baseline in pure Python, and runs the
four experiments from the report.

## Files

| Path | Contents |
|---|---|
| `aks.py` | AKS, Miller–Rabin, and helpers (perfect-power test, choice of r, polynomial arithmetic mod (X^r − 1, n)) |
| `test_aks.py` | Quick correctness checks (about 20 seconds) |
| `experiments/exp_e1_e4.py` | E1 correctness up to 16,384 and E4 which step decides |
| `experiments/exp_e2_e3.py` | E2 size of r in practice and E3 running time vs Miller–Rabin |
| `experiments/e2_exact.py` | E2 with exact r / log² n ratios |
| `experiments/figures.py` | Makes Figures 1–3 from the result files |
| `results/` | JSON output of the runs used in the report |
| `figures/` | Figures 1–3 as used in the report |

## How it works

Polynomials in Z_n[X]/(X^r − 1) are lists of r coefficients. Squaring uses
**Kronecker substitution**: the polynomial is packed into one big integer, multiplied with
Python's built-in big-integer arithmetic, then unpacked and folded mod X^r − 1. Multiplying by
X + a during square-and-multiply is a cyclic shift plus a scaled copy, so each bit of n costs
one full polynomial product.

## Running

Requires Python 3.10+. Only the figures need extra packages.

```bash
python test_aks.py                       # quick checks
python experiments/exp_e1_e4.py 16384    # E1 + E4, about 4 min on 2 cores
python experiments/exp_e2_e3.py          # E2 + E3, about 10 min
python experiments/e2_exact.py           # E2 exact ratios, about 1 min
pip install -r requirements.txt
python experiments/figures.py            # regenerate figures/
```

Results are written to `results/`. Timings depend on the machine.

## Main results

- **E1:** agrees with a sieve on every n ≤ 16,384, including all base-2 Fermat and strong pseudoprimes.
- **E2:** the chosen r stays within 19% of log² n, far below the proven ⌈log⁵ n⌉ bound.
- **E3:** a 32-bit prime takes about 42 s with AKS vs about 64 µs with Miller–Rabin; time grows like (log n)^6.5.
- **E4:** composites are rejected by the gcd step or the first identity check (a = 1); primes run all checks.
