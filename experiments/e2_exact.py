import json, math, random, aks
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
rng = random.Random(2002)
out=[]
for bits in [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512]:
    rat=[]; rs=[]
    for _ in range(8):
        n = aks.random_prime(bits, rng); r = aks.find_r(n)
        rs.append(r); rat.append(r / math.log2(n)**2)
    out.append(dict(bits=bits, r_mean=sum(rs)/8, r_min=min(rs), r_max=max(rs), ratio_mean=sum(rat)/8, ratio_max=max(rat), ratio_min=min(rat)))
    print(out[-1], flush=True)
json.dump(out, open('e2_exact.json','w'), indent=1)
