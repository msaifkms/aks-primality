"""E2 (actual r vs bounds) and E3 (running time AKS vs Miller-Rabin)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
import json, math, random, sys, time
import aks

rng = random.Random(2002)
out = {}

# ---- E2: r in practice ----
e2 = []
for bits in [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512]:
    rs = []
    for _ in range(8):
        n = aks.random_prime(bits, rng)
        rs.append(aks.find_r(n))
    L = bits  # log2 n is within 1 of bits
    e2.append(dict(bits=bits, r_min=min(rs), r_max=max(rs), r_mean=sum(rs) / len(rs),
                   log2sq=(bits - 0.5) ** 2, log5=(bits - 0.5) ** 5))
    print("E2", e2[-1], flush=True)
out["E2"] = e2

# ---- E3a: AKS running time on primes ----
e3a = []
plan = [(b, 3) for b in range(8, 31, 2)] + [(32, 1)]
for bits, reps in plan:
    for _ in range(reps):
        n = aks.random_prime(bits, rng)
        st = {}
        t = time.perf_counter()
        assert aks.aks(n, st)
        el = time.perf_counter() - t
        e3a.append(dict(bits=bits, n=n, r=st["r"], ell=st["ell"], time=el,
                        t_step2=st["t_step2"], t_step5=st["t_step5"]))
    print("E3a", bits, [round(x["time"], 3) for x in e3a if x["bits"] == bits], flush=True)
out["E3a"] = e3a

# ---- E3b: Miller-Rabin (k = 20 rounds) on primes ----
e3b = []
for bits in [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:
    ps = [aks.random_prime(bits, rng) for _ in range(3)]
    reps = 200 if bits <= 256 else (20 if bits <= 1024 else 3)
    ts = []
    for p in ps:
        t = time.perf_counter()
        for _ in range(reps):
            assert aks.miller_rabin(p, k=20, rng=rng)
        ts.append((time.perf_counter() - t) / reps)
    e3b.append(dict(bits=bits, time=sum(ts) / len(ts)))
    print("E3b", e3b[-1], flush=True)
out["E3b"] = e3b
json.dump(out, open("e2_e3.json", "w"), indent=1)
print("done")
