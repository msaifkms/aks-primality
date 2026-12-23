"""Quick correctness checks for aks.py. Run: python test_aks.py"""
import aks


def main():
    truth = aks.sieve(2000)
    for n in range(2, 2001):
        assert aks.aks(n) == bool(truth[n]), n

    # Pseudoprimes that fool simpler tests
    for n in (561, 1105, 1729, 2465):          # Carmichael numbers
        assert aks.fermat(n, 2) and not aks.aks(n)
    assert aks.mr_single_base(2047, 2) and not aks.aks(2047)   # strong pseudoprime base 2

    # Worked examples from the report
    st = {}
    assert aks.aks(31, st) and st["r"] == 29 and st["ell"] == 26
    st = {}
    assert not aks.aks(561, st) and st["r"] == 89 and st["step"] == 3

    # Miller-Rabin agrees with the sieve
    for n in range(2, 2001):
        assert aks.miller_rabin(n) == bool(truth[n]), n

    print("all checks passed")


if __name__ == "__main__":
    main()
