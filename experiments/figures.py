import json, math, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
os.chdir(os.path.join(ROOT, "results"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.grid": True,
                     "grid.alpha": 0.3, "savefig.dpi": 200})
A = json.load(open("e1_e4.json"))
B = json.load(open("e2_e3.json"))
fit = {}

# Figure 1: r vs bits
e2 = B["E2"]
bits = np.array([e["bits"] for e in e2])
fig, ax = plt.subplots(figsize=(5.2, 2.9))
ax.plot(bits, [e["r_mean"] for e in e2], "o-", color="#1f4e79", label="observed r (mean of 8 primes)")
ax.fill_between(bits, [e["r_min"] for e in e2], [e["r_max"] for e in e2], color="#1f4e79", alpha=0.2)
ax.plot(bits, (bits - 0.5) ** 2, "--", color="#c55a11", label=r"$\log^2 n$ (lower limit for $r$)")
ax.plot(bits, np.maximum(3, np.ceil((bits - 0.5) ** 5)), ":", color="#548235", label=r"$\lceil\log^5 n\rceil$ (Lemma 3 bound)")
ax.set_xscale("log", base=2); ax.set_yscale("log")
ax.set_xlabel("bit length of n"); ax.set_ylabel("r")
ax.set_xticks(bits[::2]); ax.set_xticklabels([str(b) for b in bits[::2]])
ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig1_r.png")); plt.close(fig)

# Figure 2: running time
e3a, e3b = B["E3a"], B["E3b"]
ab = sorted(set(e["bits"] for e in e3a))
at = [np.mean([e["time"] for e in e3a if e["bits"] == b]) for b in ab]
sel = [i for i, b in enumerate(ab) if b >= 14]
x = np.log2([ab[i] for i in sel]); y = np.log2([at[i] for i in sel])
slope, icpt = np.polyfit(x, y, 1)
fit["aks_slope"] = slope; fit["aks_icpt"] = icpt
fit["aks_pred_64"] = 2 ** (icpt + slope * 6)
fit["aks_pred_128"] = 2 ** (icpt + slope * 7)
fit["aks_pred_1024"] = 2 ** (icpt + slope * 10)
mb = [e["bits"] for e in e3b]; mt = [e["time"] for e in e3b]
s2, i2 = np.polyfit(np.log2(mb[4:]), np.log2(mt[4:]), 1)
fit["mr_slope"] = s2
fig, ax = plt.subplots(figsize=(5.2, 2.9))
ax.plot(ab, at, "o-", color="#1f4e79", label="AKS (this implementation)")
xs = np.array([14, 64]); ax.plot(xs, 2 ** (icpt + slope * np.log2(xs)), "--", color="#1f4e79", alpha=0.6,
                                 label=f"fit: time ∝ (log n)^{slope:.1f}")
ax.plot(mb, mt, "s-", color="#c55a11", label="Miller–Rabin, k = 20 rounds")
ax.set_xscale("log", base=2); ax.set_yscale("log")
ax.set_xlabel("bit length of the prime n"); ax.set_ylabel("seconds per test")
ax.set_xticks([8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096])
ax.set_xticklabels(["8", "16", "32", "64", "128", "256", "512", "1k", "2k", "4k"])
ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig2_time.png")); plt.close(fig)

# Figure 3: which step decides
sc, sp = A["steps_comp"], A["steps_prime"]
labels = ["Step 1\n(perfect power)", "Step 3\n(gcd)", "Step 4\n(n ≤ r)", "Step 5\n(identity fails)", "Step 6\n(all identities hold)"]
keys = ["1", "3", "4", "5", "6"]
comp = [sc.get(k, 0) for k in keys]; prim = [sp.get(k, 0) for k in keys]
fig, ax = plt.subplots(figsize=(5.2, 2.6))
xi = np.arange(len(keys)); w = 0.38
b1 = ax.bar(xi - w / 2, comp, w, color="#c55a11", label="composites")
b2 = ax.bar(xi + w / 2, prim, w, color="#1f4e79", label="primes")
for bars in (b1, b2):
    for b in bars:
        if b.get_height() > 0:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() * 1.15, str(int(b.get_height())),
                    ha="center", fontsize=7)
ax.set_yscale("log"); ax.set_ylim(0.8, 60000)
ax.set_xticks(xi); ax.set_xticklabels(labels, fontsize=7)
ax.set_ylabel("count (log scale)")
ax.legend(fontsize=7.5)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig3_steps.png")); plt.close(fig)
json.dump(fit, open("fit.json", "w"), indent=1)
print(fit)
