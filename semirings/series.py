"""Formal power series: the free ω-continuous semiring, up to the order of the factors.

A series gives each product of symbols a count, which is a natural number or infinity.  `truncated(D)` keeps only the
products with at most D factors, and gets their counts exactly right."""
import math
from collections import Counter
from functools import lru_cache

from semirings.base import Semiring
from semirings.polynomial import Generator


@lru_cache(None)
def truncated(D):
    "The semiring of series without the products that have more than `D` factors."

    class Truncated(Semiring):
        omega_continuous = True
        degree = D

        def __init__(self, terms):
            self.terms = {m: c for m, c in terms.items() if c and len(m) <= D}     # product, as a sorted tuple -> count

        @classmethod
        def lift(cls, x, *_):
            return x if isinstance(x, cls) else cls({(Generator(x),): 1})

        def __add__(self, other):
            if not isinstance(other, Truncated): return NotImplemented
            out = Counter(self.terms)
            for m, c in other.terms.items(): out[m] += c
            return Truncated(out)

        def __mul__(self, other):
            if not isinstance(other, Truncated): return NotImplemented
            out = Counter()
            for m, a in self.terms.items():
                for n, b in other.terms.items():
                    if len(m) + len(n) <= D: out[tuple(sorted(m + n, key=_order))] += a * b
            return Truncated(out)

        @classmethod
        def multiplicity(cls, x, m):
            return cls({k: c * m for k, c in x.terms.items()}) if m else cls.zero

        def star(self):
            # (c + y)* = c* (y c*)*, for the count c of the empty product.  The powers of y c* have ever more factors.
            c = self.multiplicity(self.one, math.inf if self.terms.get(()) else 1)
            y = Truncated({m: k for m, k in self.terms.items() if m}) * c
            power = total = self.one
            for _ in range(D):
                power = power * y
                total = total + power
            return c * total

        def __eq__(self, other): return isinstance(other, Truncated) and self.terms == other.terms
        def __hash__(self): return hash(frozenset(self.terms.items()))
        def metric(self, other): return distance(self.terms, other.terms)

        def __repr__(self):
            terms = sorted((len(m), sorted(map(repr, m)), c) for m, c in self.terms.items())
            return ' + '.join(('' if c == 1 else '∞#' if c == math.inf else f'{c}#') + ('*'.join(xs) or '()') for _, xs, c in terms) or '0#()'

    Truncated.zero = Truncated({})
    Truncated.one = Truncated({(): 1})
    return Truncated


def _order(x): return x.number


def distance(f, g):
    """The distance of two series, given as {product: count}: the maximum of 2^-|m| / (1 + min(f(m), g(m))) over the
    products m whose counts differ.

    This is an ultrametric, and sums and products never increase it.  Large counts are close to infinity, so
    counts that grow without end converge.

    Close series need not have close values: the series 2^n has the limit 0, and the number 2^n does not."""
    return max((0.5 ** len(m) / (1 + min(f.get(m, 0), g.get(m, 0))) for m in {*f, *g} if f.get(m, 0) != g.get(m, 0)), default=0)
