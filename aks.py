"""AKS primality test (Agrawal-Kayal-Saxena, Annals of Math. 2004) and Miller-Rabin baseline.

Polynomials in Z_n[X]/(X^r - 1) are lists of r coefficients. Multiplication uses
Kronecker substitution: each polynomial is packed into one big integer, the integers
are multiplied with Python's built-in bignum arithmetic, and the product is unpacked,
folded mod X^r - 1 and reduced mod n.
"""
import math
import random
import time
from math import gcd, isqrt


# ---------- helpers ----------
def log2(n):
    return math.log2(n)


def iroot(n, k):
    """floor(n ** (1/k)) for integers."""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + k - 1) // k)  # upper bound
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    while x ** k > n:
        x -= 1
    while (x + 1) ** k <= n:
        x += 1
    return x


def is_perfect_power(n):
    """Step 1: return True if n = a^b with a >= 2, b >= 2."""
    for b in range(2, n.bit_length() + 1):
        a = iroot(n, b)
        if a >= 2 and a ** b == n:
            return True
    return False


def mult_order_exceeds(n, r, bound):
    """True if ord_r(n) > bound (assumes gcd(n, r) = 1)."""
    x = 1
    nm = n % r
    for _ in range(1, bound + 1):
        x = (x * nm) % r
        if x == 1:
            return False
    return True


def find_r(n):
    """Step 2: smallest r with ord_r(n) > log^2 n."""
    bound = math.floor(log2(n) ** 2)
    # ord_r(n) <= r - 1, so no r <= bound + 1 can qualify; skipping them keeps r minimal.
    r = max(2, bound + 2)
    while True:
        if gcd(r, n) == 1 and mult_order_exceeds(n, r, bound):
            return r
        r += 1


def euler_phi(m):
    result, p, x = m, 2, m
    while p * p <= x:
        if x % p == 0:
            while x % p == 0:
                x //= p
            result -= result // p
        p += 1
    if x > 1:
        result -= result // x
    return result


# ---------- polynomial arithmetic mod (X^r - 1, n) ----------
class PolyRing:
    def __init__(self, n, r):
        self.n, self.r = n, r
        bits = 2 * n.bit_length() + r.bit_length() + 1
        self.w = (bits + 7) // 8  # bytes per slot

    def pack(self, c):
        w = self.w
        return int.from_bytes(b"".join(x.to_bytes(w, "little") for x in c), "little")

    def mul(self, a, b):
        n, r, w = self.n, self.r, self.w
        prod = self.pack(a) * self.pack(b)
        raw = prod.to_bytes((2 * r) * w, "little")
        out = [0] * r
        frm = int.from_bytes
        for i in range(2 * r - 1):
            v = frm(raw[i * w:(i + 1) * w], "little")
            if v:
                out[i % r] += v
        return [x % n for x in out]

    def mul_x_plus_a(self, p, a):
        """p * (X + a): a cheap shift-and-add instead of a full product."""
        n, r = self.n, self.r
        shifted = [p[-1]] + p[:-1]  # X * p, folded mod X^r - 1
        return [(s + a * c) % n for s, c in zip(shifted, p)]

    def pow_x_plus_a(self, a, e):
        """(X + a)^e mod (X^r - 1, n), left-to-right square-and-multiply."""
        one = [1] + [0] * (self.r - 1)
        res = one
        for bit in bin(e)[2:]:
            res = self.mul(res, res)
            if bit == "1":
                res = self.mul_x_plus_a(res, a)
        return res

    def rhs(self, a, e):
        """X^e + a mod (X^r - 1, n)."""
        c = [0] * self.r
        c[e % self.r] = 1
        c[0] = (c[0] + a) % self.n
        return c


# ---------- AKS ----------
def aks(n, stats=None):
    """Return True if n is prime. If stats is a dict, record r, ell, deciding step, timings."""
    if stats is None:
        stats = {}
    t0 = time.perf_counter()
    if n < 2:
        stats["step"] = 0
        return False
    # Step 1
    if is_perfect_power(n):
        stats.update(step=1, time=time.perf_counter() - t0)
        return False
    # Step 2
    r = find_r(n)
    stats["r"] = r
    t2 = time.perf_counter()
    stats["t_step2"] = t2 - t0
    # Step 3
    for a in range(2, min(r, n - 1) + 1):
        g = gcd(a, n)
        if 1 < g < n:
            stats.update(step=3, witness=a, time=time.perf_counter() - t0)
            return False
    # Step 4
    if n <= r:
        stats.update(step=4, time=time.perf_counter() - t0)
        return True
    # Step 5
    phi = euler_phi(r)
    ell = math.floor(math.sqrt(phi) * log2(n))
    stats["ell"] = ell
    ring = PolyRing(n, r)
    t5 = time.perf_counter()
    for a in range(1, ell + 1):
        if ring.pow_x_plus_a(a, n) != ring.rhs(a, n):
            stats.update(step=5, witness=a, time=time.perf_counter() - t0,
                         t_step5=time.perf_counter() - t5)
            return False
    stats.update(step=6, checks=ell, time=time.perf_counter() - t0,
                 t_step5=time.perf_counter() - t5)
    return True


# ---------- Miller-Rabin ----------
def miller_rabin(n, k=20, bases=None, rng=random):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    if bases is None:
        bases = [rng.randrange(2, n - 1) for _ in range(k)]
    for a in bases:
        a %= n
        if a in (0, 1, n - 1):
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def mr_single_base(n, a):
    """Strong probable-prime test to one base (no trial division)."""
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    x = pow(a, d, n)
    if x in (1, n - 1):
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


DET_BASES_64 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)  # exact for n < 2^64


def is_prime_64(n):
    """Deterministic Miller-Rabin, exact for n < 2^64."""
    return miller_rabin(n, bases=DET_BASES_64)


def fermat(n, a=2):
    return pow(a, n - 1, n) == 1


def random_prime(bits, rng):
    while True:
        n = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if miller_rabin(n, k=40, rng=rng):
            return n


def sieve(N):
    s = bytearray([1]) * (N + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(N) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return s
