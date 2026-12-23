"""E1 (correctness) and E4 (which step decides), exhaustive up to N plus special sets."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
import json, random, sys, time
from multiprocessing import Pool
import aks

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1 << 14


def run(n):
    st = {}
    res = aks.aks(n, st)
    return n, res, st


def chernick(limit_k, min_factor):
    """Carmichael numbers (6k+1)(12k+1)(18k+1) with all three factors prime."""
    out = []
    for k in range(1, limit_k):
        p, q, s = 6 * k + 1, 12 * k + 1, 18 * k + 1
        if all(aks.is_prime_64(x) for x in (p, q, s)) and p > min_factor:
            out.append((p * q * s, (p, q, s)))
    return out


if __name__ == "__main__":
    t0 = time.time()
    truth = aks.sieve(N)
    with Pool(2) as pool:
        results = pool.map(run, range(2, N + 1), chunksize=64)
    mism = [n for n, res, _ in results if res != bool(truth[n])]
    steps_comp, steps_prime = {}, {}
    for n, res, st in results:
        d = steps_prime if truth[n] else steps_comp
        d[st["step"]] = d.get(st["step"], 0) + 1
    fermat_fail = [n for n in range(3, N + 1, 2) if not truth[n] and aks.fermat(n, 2)]
    spsp2 = [n for n in range(3, N + 1, 2) if not truth[n] and aks.mr_single_base(n, 2)]
    prime_time = sum(st["time"] for n, _, st in results if truth[n])
    comp_time = sum(st.get("time", 0) for n, _, st in results if not truth[n])
    out = dict(N=N, mismatches=mism, n_primes=sum(truth), steps_comp=steps_comp,
               steps_prime=steps_prime, fermat_base2_pseudoprimes=fermat_fail,
               strong_pseudoprimes_base2=spsp2, total_time_primes=prime_time,
               total_time_composites=comp_time, wall=time.time() - t0)
    print("exhaustive done", time.time() - t0, flush=True)

    # Special set A: Carmichael numbers whose factors all exceed r (survive steps 1-4)
    rng = random.Random(4171)
    carm = []
    for n, fac in chernick(3000, 0):
        st = {}
        r = aks.find_r(n)
        if min(fac) > r:  # step 3 cannot see a factor
            res = aks.aks(n, st)
            carm.append(dict(n=n, factors=fac, bits=n.bit_length(), aks=res,
                             fermat2=aks.fermat(n, 2), **st))
        if len(carm) >= 6:
            break
    out["carmichael_large"] = carm
    print("carmichael done", time.time() - t0, flush=True)

    # Special set B: balanced semiprimes p*q with p, q > r (step 3 cannot catch them)
    semi = []
    while len(semi) < 20:
        p = aks.random_prime(16, rng)
        q = aks.random_prime(16, rng)
        if p == q:
            continue
        n = p * q
        st = {}
        res = aks.aks(n, st)
        semi.append(dict(n=n, p=p, q=q, bits=n.bit_length(), aks=res, **st))
    out["semiprimes"] = semi
    print("semiprimes done", time.time() - t0, flush=True)

    # Special set C: random composites of 20-40 bits
    rc = {}
    cnt = 0
    while cnt < 300:
        b = rng.randint(20, 40)
        n = rng.getrandbits(b) | (1 << (b - 1))
        if aks.is_prime_64(n):
            continue
        st = {}
        aks.aks(n, st)
        rc[st["step"]] = rc.get(st["step"], 0) + 1
        cnt += 1
    out["random_composites_20_40_bits"] = rc
    out["wall_total"] = time.time() - t0
    json.dump(out, open("e1_e4.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("fermat_base2_pseudoprimes",)}, indent=1)[:6000])
