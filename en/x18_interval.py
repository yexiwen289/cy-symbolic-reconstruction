"""Rigorous interval-arithmetic attempt at LOWER bounds for X18 instanton numbers.

Each coefficient is an exact Fraction interval [lo, hi] enclosing the true value.
The whole pipeline is run in this ring; if the final interval for y_{j,k}
excludes 0, we get a rigorous sign and a rigorous magnitude lower bound |y|>=lo.
For gcd(j,k)=1, n_{j,k}=y_{j,k}/j^3 with NO Moebius cancellation, so this
transfers directly to a rigorous instanton lower bound.
"""
from fractions import Fraction as F
from math import gcd, log10
import x18_fast as FA


class Iv:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = F(lo) if hi is None else F(hi)
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return self + (-o)

    def __rsub__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return o + (-self)

    def __mul__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        prods = (a * c, a * d, b * c, b * d)
        return Iv(min(prods), max(prods))

    __rmul__ = __mul__

    def __eq__(self, o):
        if not isinstance(o, Iv):
            o = Iv(o)
        return self.lo == o.lo and self.hi == o.hi

    def __bool__(self):
        return not (self.lo == 0 and self.hi == 0)

    def __repr__(self):
        return f"Iv({float(self.lo):.3g},{float(self.hi):.3g})"


class IntervalRing:
    uses_newton_inv = True    # Newton g<-g(2-fg) has correct signs; geometric branch drops signs

    def __init__(self):
        self.p = None

    def coerce(self, fr):
        fr = F(fr)
        return Iv(fr)

    def invc(self, c):
        # c is Iv; must not straddle 0
        assert c.lo > 0 or c.hi < 0 or (c.lo == c.hi != 0), c
        return Iv(1 / c.hi, 1 / c.lo)

    def expdiv(self, n):
        from math import factorial
        return Iv(F(1, factorial(n)))

    def reduce(self, c):
        return c if isinstance(c, Iv) else Iv(c)

    @staticmethod
    def is_zero(c):
        if isinstance(c, Iv):
            return c.lo == 0 and c.hi == 0
        return c == 0


def interval_yukawa(N, w_exact=None):
    """Run pipeline in interval ring. If w_exact given (dict from x18_exact),
    inject the mirror map as degenerate point-intervals to avoid fixed-point
    interval blowup (isolates cancellation to the algebraic Yukawa part)."""
    R = IntervalRing()
    v0f, S1f, S2f = FA.rational_input(N)
    v0 = FA.conv_series(v0f, N, R)
    S1 = FA.conv_series(S1f, N, R)
    S2 = FA.conv_series(S2f, N, R)
    if w_exact is None:
        w1, w2 = FA.invert_mirror(N, R, v0, S1, S2)
    else:
        e1, e2 = w_exact
        w1 = {k: Iv(v) for k, v in e1.items() if sum(k) <= N}
        w2 = {k: Iv(v) for k, v in e2.items() if sum(k) <= N}

    tw1 = FA.shift_div(w1, 0, N)
    tw2 = FA.shift_div(w2, 1, N)
    dtw1 = FA.d_q1(tw1, N, R)
    dtw2 = FA.d_q1(tw2, N, R)
    A1 = FA.addp({(0, 0): R.coerce(F(1))},
                 FA.mulp(dtw1, FA.invp(tw1, N, R), N, R), N, R)
    B1 = FA.mulp(dtw2, FA.invp(tw2, N, R), N, R)
    phat = FA.addp(FA.scalep(B1, R.coerce(F(1, 3)), R), A1, N, R)
    Qhat = B1

    one = {(0, 0): R.coerce(F(1))}
    base = FA.addp(one, FA.scalep(w1, R.coerce(F(432)), R), N, R)
    D = FA.addp(FA.powp(base, 3, N, R),
                FA.scalep(FA.mulp(FA.powp(w1, 3, N, R), w2, N, R),
                          R.coerce(F(-27 * 432 ** 3)), R), N, R)
    invD = FA.invp(D, N, R)
    inv_1m27w2 = FA.invp(FA.addp(one, FA.scalep(w2, R.coerce(F(-27)), R), N, R), N, R)

    phat2 = FA.mulp(phat, phat, N, R)
    phat3 = FA.mulp(phat2, phat, N, R)
    Qhat2 = FA.mulp(Qhat, Qhat, N, R)
    Qhat3 = FA.mulp(Qhat2, Qhat, N, R)
    w1_2 = FA.mulp(w1, w1, N, R)
    w1_3 = FA.mulp(w1_2, w1, N, R)

    T1 = FA.scalep(FA.mulp(phat3, invD, N, R), R.coerce(F(432 ** 3, 18 ** 3 * 1536)), R)
    T2 = FA.scalep(FA.mulp(FA.mulp(FA.mulp(w1, phat2, N, R), Qhat, N, R), invD, N, R),
                   R.coerce(F(432 ** 3, 20736)), R)
    T3 = FA.scalep(FA.mulp(FA.mulp(FA.mulp(w1_2, phat, N, R), Qhat2, N, R), invD, N, R),
                   R.coerce(F(432 ** 3, 144)), R)
    bracket = FA.addp(FA.scalep(FA.mulp(w1_3, invD, N, R), R.coerce(F(432 ** 3)), R),
                      FA.scalep(inv_1m27w2, R.coerce(F(-1)), R), N, R)
    T4 = FA.scalep(FA.mulp(bracket, Qhat3, N, R), R.coerce(F(1, 3)), R)

    ysum = FA.addp(FA.addp(FA.addp(T1, T2, N, R), T3, N, R), T4, N, R)
    v0q = FA.compose(v0, w1, w2, N, R)
    return FA.mulp(ysum, FA.invp(FA.powp(v0q, 2, N, R), N, R), N, R)


def analyze(N, use_exact_w=True):
    import x18_exact as EX
    w_exact = EX.invert_mirror(N) if use_exact_w else None
    y = interval_yukawa(N, w_exact=w_exact)
    print(f"N={N}, use_exact_w={use_exact_w}, terms={len(y)}")
    # sign / width diagnostics on primitive k=1 slice
    print("  k=1 slice (gcd=1):  j : [lo,hi] log10   sign-certain?")
    certain = 0
    total = 0
    for j in range(1, N - 2):
        iv = y.get((j, 1))
        if iv is None:
            continue
        total += 1
        s = '+' if iv.lo > 0 else '-' if iv.hi < 0 else '?'
        if s != '?':
            certain += 1
        llo = log10(float(abs(iv.lo))) if iv.lo != 0 else float('-inf')
        lhi = log10(float(abs(iv.hi))) if iv.hi != 0 else float('-inf')
        print(f"    ({j},1) [{llo:.2f},{lhi:.2f}] {s}")
    print(f"  sign-certain {certain}/{total}")
    return y


if __name__ == '__main__':
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    analyze(N)
