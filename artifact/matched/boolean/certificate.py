#!/usr/bin/env python3
"""Arithmetic accounting for bit products. Uses no timing measurements.

The event is a failure anywhere in one packed load, product and release.
Bound fixed inputs independently of the keys and sum over 2**20 such
executions. The switch schedule, primes, and charge for each operation are
derived from command-line arguments, never inferred from success counts.
"""
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from math import ceil, gcd, isqrt, log2, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from certify import FACTORS, cdf_digest, digits, require, tensor_certificate
from auxiliary import prime
from bounds import tile

# Table 5.2 in the 2024 HE guidelines. This screens ternary power-of-two
# choices. It is not an estimate for structural or joint assumptions.
CAP = {4096: 106, 8192: 214, 16384: 430, 32768: 868, 65536: 1747}
TARGET = 60
GATES = 1 << 20
OUTPUT = 1179649


def root(x):
    """Rational upper bound on a square root, including fractional x."""
    x = F(x) * 2**64
    m = isqrt(x.numerator // x.denominator)
    return F(m + (m*m < x), 1 << 32)


@cache
def check_gaussian():
    # The difference of adjacent 384-bit thresholds is the exact mass
    # of an absolute value. The sign word is independent.
    with localcontext() as ctx:
        ctx.prec = 155
        weights = [Decimal(1)] + [2*(-Decimal(25*i*i)/512).exp() for i in range(1, 65)]
        cuts = [int(sum(weights[:j]) * 2**384 / sum(weights)) for j in range(66)]
        cuts[-1] = 2**384
        moment = F(sum(i*i*(y-x) for i, (x, y) in enumerate(zip(cuts, cuts[1:]))), 2**384)
        require(F(319, 100)**2 <= moment <= 16, "Gaussian moment")
        from hashlib import sha256
        require(sha256(b"".join(x.to_bytes(48, "big") for x in cuts[1:-1])).hexdigest()
                == cdf_digest(), "Gaussian table")
        return moment


@cache
def split(step, width, count):
    result = []
    require(21 <= width <= 60, "limb width")
    z = ((1 << width) - 2)//step * step + 1
    while len(result) < count:
        require(z > 1 << (width-1), "exhausted split primes")
        if prime(z):
            result.append(z)
        z -= step
    return tuple(result)


def draw(step):
    used = Counter()

    def take(width, count):
        if not count:
            return ()
        old = used[width]
        used[width] += count
        return split(step, width, used[width])[old:]
    return take


@dataclass(frozen=True)
class Bound:
    name: str
    n: int
    slots: int
    P: tuple
    Q: tuple
    cuts: dict
    dd: int
    T: tuple = ()
    maps: tuple = ()
    calls: tuple = ()

    @property
    def error(self):
        return sum(self.cuts.values(), F())

    @property
    def ideal_ctr(self):
        # Upper-bound all scalar translations by eight per DD. The
        # release alone draws an entire polynomial per output. For a
        # *single stream* spanning the 2^20 operations we allow 2^42
        # accepted words and the same 2^44-block conditioning argument.
        release = self.n*(len(self.P) if self.T else len(self.Q))
        total = self.n*(self.dd//2-1) if self.name=="crt" else (1+int("chain" in self.name))*release
        words = (8*self.dd + 12)*len(self.Q) + total
        require(words*GATES < 2**42, "CTR word count")
        return (self.error + F(1, 2**512))/(1 - F(1, 2**41))

    @property
    def passes(self):
        return self.ideal_ctr*2**TARGET <= 1

    def summary(self):
        return ("n=%d slots=%d p=%d q=%d dd=%d bits=%s program=%s certified=%d" %
                (self.n, self.slots, prod(self.P).bit_length(), prod(self.Q).bit_length(),
                 self.dd, digits(self.ideal_ctr), digits(self.ideal_ctr*GATES), self.passes))


def bks_bound(name, n, slots, P, D, message, noise, dd):
    check_gaussian()
    require(gcd(prod(P), prod(D)) == 1, "BKS factors")
    return Bound(name, n, slots, P, P+D,
                 {"message": F(message, prod(P)), "noise": F(noise, prod(D)),
                  "release": F(slots, prod(P+D))}, dd)


def scalar():
    n = 8192
    take = draw(2*n)
    P, D = take(37, 2), take(43, 1)+take(44, 1)
    message = 2 + F(4*n, 3)
    noise = 4*n*4*root(1 + F(4*n, 3))
    return bks_bound("bks", n, 1, P, D, message, noise, 4)


def raw(lg, degree, a, b):
    """Unreduced BKS over CRT. Include every prefix and its live tag."""
    n = 1 << lg
    require(2 <= degree <= 32 and a > 0 and b > 0, "raw program")
    require(prime(OUTPUT) and OUTPUT % (2*n) == 1, "common output field")
    primes = split(2*n, 60, a+b)
    P, D = (OUTPUT,)+primes[:a], primes[a:]
    require(prod(P+D).bit_length() <= CAP[n], "CRT parameters")
    z = 1
    message = noise = 0
    for i in range(degree):
        noise += 2*n*4*root(1+F(4*n,3))*(n*z if i else 1)
        z *= (OUTPUT//2)*(n if i else 1)
        message += n*(1+root(F(2*n,3)))*z
    # Output is a limb of p. No centered conversion at release.
    return Bound("crt",n,n,P,P+D,{"message":message/prod(P), "noise":noise/prod(D)},2*degree,
                 calls=((2,0,2,0),)*degree)


def interval(name):
    # Distinguish client-packed inputs from server aggregation of 32
    # independently encrypted scalar pairs. Both charge every output.
    n, s = (16384, 64) if "64" in name else (8192, 32)
    widths = {"interval-32": (42, 45, 46), "interval-64": (42, 45, 46),
              "interval-32-wide": (43, 44, 45), "interval-64-wide": (45, 46, 46),
              "interval-32-bounded": (44, 50, 50), "interval-64-bounded": (47, 51, 51)}
    take = draw(2*n)
    a, b, c = widths[name]
    P, D = take(a, 2), take(b, 1)+take(c, 1)
    d = n-s*s
    allowed = [j for j in range(n+1-s) if s*j % (n+1) < n-s*(s-1)][:d]
    blocks = 1+sum(y != x+1 for x,y in zip(allowed, allowed[1:]))
    require(len(allowed) == d and blocks <= s, "interval support")
    hs = [1 << i for i in range(s.bit_length()-1)]
    # Multiplication by the binary masks only requires a first moment.
    message = (1 + F(d, 2))*(s+s*s) + F(d*s, 2)
    message += sum((d*s*s + s**3*h + n*s*root(2*h))/4 for h in hs)
    noise = n*4*(2*(1+s)*root(1+d) + s*sum(root(2*h) for h in hs) + root(s))
    return bks_bound(name, n, s, P, D, message, noise, 5+len(hs))


@cache
def tensor_axes(layout):
    groups = list(FACTORS)
    if layout == 1:
        groups[0] = (3, 27, 2, 3, (0, 1, 3, 7, 8), 18)
    if layout == 2:
        groups[1] = (5, 5, 2, 2, (0, 1), 4)
    return tuple(groups)


@cache
def tensor_rows(layout):
    """Independent envelope for Kim's C2. Power-basis, integer arithmetic.

    For each giant j>0, build the block operator V_j on the one active
    axis. Check its row norm against the independent signed-suite audit.
    Apply the entrywise absolute value to the pair-count envelope.
    """
    axes = tensor_axes(layout)
    mu = 8*prod(m-m//p for p,m,*_ in axes)
    if not layout:
        mu, schedules, _ = tensor_certificate()
    envelope, normalized = [], []
    for _, m, _, _, a, _ in axes:
        c = Counter(x+y for x in a for y in a)
        require(all(c[2*z] == 1 for z in a), "C2 addresses")
        envelope.append(sum(z*z for z in c.values()))
        normalized.append(m*m*len(a))
    giants, babies = [], []
    for i, (prime_base, m, g, b, A, _) in enumerate(axes):
        h = m//prime_base
        n = m-h
        other = prod(normalized[:i])*prod(envelope[i+1:])
        C = Counter(x+y for x in A for y in A)
        require(n % b == 0 and max(C) < n and len({pow(g,j,m) for j in range(n)}) == n,
                "baby degrees")
        babies.extend([root(other*envelope[i])]*(b-1))
        projection = [[0]*n for _ in range(n)]
        for j in range(n//b):
            J = pow(g, -j*b, m)
            block = [[0]*n for _ in range(n)]
            # m times the trace dual of the t-th monomial is
            # X^(-t)(1-X^((1+floor(t/h))*h)).
            for d in range(b):
                u = pow(g, d, m)
                for t in (2*x for x in A):
                    for shift, sign in ((0, 1), ((1+t//h)*h, -1)):
                        for v in range(n):
                            w = (J*t + u*(v-t+shift)) % m
                            if w < n:
                                block[w][v] += sign
                            else:
                                for k in range(w-n, n, h):
                                    block[k][v] -= sign
            for w,row in enumerate(block):
                r = pow(g, j*b, m)*w % m
                for y in ([r] if r < n else range(r-n,n,h)):
                    for k,entry in enumerate(row):
                        projection[y][k] += entry if r < n else -entry
            if j == 0:
                continue
            if not layout:
                require(max(sum(map(abs,r)) for r in block) == schedules[i][1][j-1], "C2 block operator")
            sq = sum(sum(abs(r[k])*C[k] for k in C)**2 for r in block)
            giants.append(root(other*sq))
        require(all(x == m*int(k==w and k in {2*a for a in A})
                    for w,row in enumerate(projection) for k,x in enumerate(row)), "C2 projector")
    slots = prod(len(a) for *_,a,_ in axes)
    return mu, root(prod(envelope)), sum(giants+babies) + root(slots), len(giants)+len(babies)+5


def tensor(name, width, limbs, layout=0):
    # For any coefficient, at most L monomials from either factor
    # contribute per fixed index of the other. This remains true when
    # a secret monomial is acted on by an automorphism before reduction.
    require(limbs % 2 == 0 and limbs >= 4, "Tensor limbs")
    if name == "c2":
        require(0 <= layout <= 2, "C2 layout")
        axes = tensor_axes(layout)
        n = prod(m-m//p for p,m,*_ in axes)
        s = prod(len(a) for *_,a,_ in axes)
        conductor, L, paths = prod(m for _,m,*_ in axes), 8, [2]
    else:
        require(0 <= layout <= 4, "C1 layout")
        m1 = (512,256,128,512,256)[layout]
        m2 = (243,243,243,81,125)[layout]
        prime_base = 5 if layout==4 else 3
        a, b = m1//2, m2-m2//prime_base
        n, s, conductor, L = a*b, min(a,b), m1*m2, 2
        paths = {"c1a":[0], "c1b":[1], "paired":[0,1]}[name]
    primes = split(2*conductor, width, limbs)
    P, D = primes[:limbs//2], primes[limbs//2:]
    message = noise = dd = 0
    for path in paths:
        if path == 2:
            mu, post, switches, dd = tensor_rows(layout)
        else:
            mu = n*2
            # The output position fixes the passive coordinate (one
            # connector column); each of two monomials admits one or
            # two contributing memory terms, even after conjugating.
            copies = [1]
            order = a if path==0 else b
            total = 2
            while total < order:
                radix = 2 if path==0 or prime_base==5 and total==2 else prime_base
                copies.extend([total]*(radix-1))
                total *= radix
            require(total == order, "C1 trace")
            post = (2 if path == 0 else 4)*root(n)
            switches = sum(copies)*post
            dd += 4+len(copies)
        # Value and tag at Load and Mult. We include the same scalar
        # bound for the tag and for the untagged output.
        message += n*(1+L)*(root(s)+post) + n*L*switches
        noise += 2*n*4*root(1+F(4*mu,3))*(1+L*s) + n*4*L*switches
    return bks_bound(name, n, s, P, D, message, noise, dd)


@cache
def rectangles(lg, r, m, schedule):
    b, c = 1 << ((lg+1)//2), 1 << (lg//2)
    early = ((1,1), (3,5), (3,4), (3,4))[schedule]
    final = ((1,1), (5,2), (4,1), (5,1))[schedule]
    return (tile(b, 1, 1, r, early), tile(c-1, 2, r, 1, early),
            tile(c-1, 2, 1, m, early), tile(b, 1, m, 1, final))


@cache
def params(lg, nf, width, pw, np, qw, nq):
    take = draw(2 << lg)
    limbs = max(2, nf)
    a, b = divmod(width, limbs)
    T = take(a, limbs-b) + take(a+1, b)
    P = take(pw, np)
    Q = take(qw, nq)
    require(len(set(T+P+Q)) == len(T+P+Q), "CRT factors")
    return T, P, Q


def full(name, lg, bits, pw, np, qw, nq, r, m, schedule, *stages):
    nf = int(name[-1]) if name[-1].isdigit() else 1
    kind = name[:-1] if nf > 1 else name
    if stages:
        require(len(stages)==4 and "-staged" in kind and nf==1 and "-fused" not in kind, "stages")
        kind = kind.replace("-staged", "")
    require(1 <= nf <= 4 and kind in
            ("fixed", "leveled", "fixed-chain", "leveled-chain", "fixed-fused", "leveled-fused"), "mode")
    fused = kind.endswith("-fused")
    chain = kind.endswith("-chain")
    leveled = kind.startswith("leveled")
    n = 1 << lg
    b, c = 1 << ((lg+1)//2), 1 << (lg//2)
    T, P, Q = params(lg, nf, bits, pw, np, qw, nq)
    t, p, q = prod(T), prod(P), prod(Q)
    aa, ab, ba, bb = stages or (np,nq,np,nq)
    require(0 < aa <= np and 0 < ba <= np and aa < ab <= nq and ba < bb <= nq, "prefix counts")
    pa, qa, pb, qb = prod(P[:aa]), prod(Q[:ab]), prod(P[:ba]), prod(Q[:bb])
    require(q.bit_length() <= CAP[n], "ternary parameter screen")
    branches = (t,) if nf == 1 else T
    k = max(branches).bit_length()-1
    fw = (k+r-1)//r
    rw = (k+m-1)//m
    maps = rectangles(lg, r, m, schedule)
    (i,j), (a,l), (u,g), (v,h) = maps
    # Per component, E ||z*s||_1 <= n*sqrt(2n/3)*height(z).
    # Keep the pre-shift ideal differences deterministic. Never condition
    # the distribution of a secret or an error on previous success.
    tag = n*root(F(2*n,3))
    pair = n + tag
    err = n*root(F(21*n,2))
    steps = 2+int(chain)
    resets, releases = steps-int(fused), steps-1
    switch, inner, last, base = 0, 0, 0, 0
    first, second, cast, input_a, input_b = 0, 0, 0, 0, 0
    for factor in branches:
        half = factor//2
        Fw = half if r == 1 else (1 << fw)-1
        require(half < 1 << (fw*r), "forward split")
        # Phase of a direct encryption, including W e_link for the
        # independent-key variant. 21 is the maximum absolute error.
        phase = n*half + p*21*((2*n+1) + int(leveled)*n*half)
        require(2*phase < q, "phase")
        z = 1
        for st in range(steps):
            if st and not fused:
                low = b*n*Fw
                first += i + r*j*i*n*Fw
                second += r*a*low + l*r*a*c*half*low
                if stages:
                    cast += r*low
                z = 2*c*(c-1)*r*half*low
                input_b += z
            else:
                input_a += z
            base += 2*n*n*z*phase
            z = half if st == 0 else n*half*z
            if st == 0 and fused:
                continue
            d = m if st else 1
            digit = half if d == 1 else (1 << rw)-1
            require(d == 1 or half < 1 << (rw*d), "reverse split")
            low = 2*c*(c-1)*digit*z
            switch += u*z + d*g*u*c*digit*z + d*v*low
            inner += pair*d*v*low
            # The last giant steps act directly in R_q. Radix
            # recombination uses the original (unsplit) centered digit.
            row = 2*c*(c-1)*half**2*z*h*v*n
            last += row*(pair+t*err)
    calls = []
    for st in range(steps):
        pre, post = st > 0 and not fused, st > 0 or not fused
        d = m if st else 1
        aut = pre*(i+r*(j+a)+l) + post*(u+d*(g+v)+h)
        outer = 2 + pre*(i+r*(1+a)+1) + post*(u+d*(1+v)+2)
        public = pre*r*(b+2*(c-1)) + post*(2*(c-1)*d+b)
        if not leveled:
            # Each baby list starts at the identity. The vertical giant
            # list also does. In a horizontal giant list, look for the
            # exponent (c/2 - 1). Keep all these terms in the error sum.
            aut -= pre*(1+2*r+int((c//2-1)%a==0))
            aut -= post*(2+d*(1+int((c//2-1)%u==0)))
            outer -= pre*(1+r)+post*(1+d)
        calls.append((nf*(aut+2), nf*aut, nf*outer, 2*nf*public))
    return Bound(name, n, n, P, Q, {
        "inner": (inner + pair*switch)/p + pair*(F(first+cast+input_a,pa) + F(second+input_b,pb)),
        "outer": (base+last+(tag+p*err)*switch)/q + (tag+pa*err)*first/qa + (tag+pb*err)*second/qb,
        "reset": pair*resets/t, "release": F(n*releases,pa)},
        sum(dd for dd, *_ in calls), T, maps, tuple(calls))


@cache
def certify(command):
    name, *args = command.split()
    if name == "bks":
        return scalar()
    if name == "crt":
        return raw(*map(int, args))
    if name.startswith("interval-"):
        return interval(name)
    if name in ("c1a", "c1b", "paired", "c2"):
        return tensor(name, *map(int, args))
    return full(name, *map(int, args))


if __name__ == "__main__":
    commands = sys.argv[1:] or ["bks", "interval-32", "interval-64-wide",
                               "c1a 54 4", "c1b 54 4", "paired 54 4", "c2 54 4"]
    for command in commands:
        result = certify(command)
        print(command, result.summary())
        require(result.passes, "arithmetic budget")
