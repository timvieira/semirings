"""The free semiring, and the homomorphisms out of it."""
import math
from collections import defaultdict

from semirings.base import Semiring


class Free(Semiring):
    """The free semiring: polynomials, whose coefficients are natural numbers or infinity.  Products keep their order.

    The generators can be anything that is hashable.  No generator has a meaning, not even the numbers 0 and 1.
    So 2 * 3 is not 6, and 2 + 2 is two times the generator 2.

    What makes it free: each map from the generators to a semiring S extends to exactly one homomorphism to S,
    which is `value.map(S, f)`.  So we can compute first, and choose the semiring later.

    `commutative()` forgets the order, and `metric` ignores it.  `==` does not.

    `star(x)` is a new generator, except for a constant x.  `map` sends it to the star in S.  So the values are closed
    under star, but `==` does not know the law star(x) = 1 + x star(x).  It can miss that two values with a star are
    equal, and never says that different ones are equal."""

    omega_continuous = False     # x = 1 + x x has no solution here

    def __init__(self, terms):
        self.terms = {m: c for m, c in terms.items() if c}      # monomial -> coefficient
        self._hash = None

    @classmethod
    def lift(cls, x, *_):
        return x if isinstance(x, cls) else cls({(_key(x),): 1})

    def __add__(self, other):
        if not isinstance(other, Free): return NotImplemented
        out = defaultdict(int, self.terms)
        for m, c in other.terms.items(): out[m] += c
        return Free(out)

    def __mul__(self, other):
        if not isinstance(other, Free): return NotImplemented
        out = defaultdict(int)
        for m, a in self.terms.items():
            for n, b in other.terms.items():
                out[m + n] += a * b
        return Free(out)

    @classmethod
    def multiplicity(cls, x, m):
        return cls({k: c * m for k, c in x.terms.items()}) if m else cls.zero

    def star(self):
        if self == self.zero: return self.one
        if set(self.terms) == {_UNIT}: return self.multiple(math.inf)
        return self.lift(Star(self))

    def map(self, S, f=None):
        "The homomorphism to the semiring `S` that sends each generator `x` to `f(x)`."
        if f is None: f = S.lift
        def image(g):
            x = g[1]
            return S.star(x.x.map(S, f)) if isinstance(x, Star) else f(x)
        return S.sum(S.multiplicity(S.product(map(image, m)), c) for m, c in self.terms.items())

    def __eq__(self, other):
        return isinstance(other, Free) and self.terms == other.terms

    def __hash__(self):
        if self._hash is None: self._hash = hash(frozenset(self.terms.items()))
        return self._hash

    def __lt__(self, other):       # an arbitrary order
        return repr(self) < repr(other)

    def metric(self, other):
        return 0 if self == other or self.commutative() == other.commutative() else math.inf

    def commutative(self):
        "The same value with the factors of each product in one fixed order."
        out = defaultdict(int)
        for m, c in self.terms.items():
            m = [_key(Star(x.x.commutative())) if isinstance(x, Star) else (b, x) for b, x in m]
            out[tuple(sorted(m, key=repr))] += c
        return Free(out)

    def __repr__(self):
        def monomial(m, c):
            xs = [str(x) for _, x in m]
            if c != 1 or not xs: xs.insert(0, f'<{c}>')         # a count, and not the generator with this name
            return '*'.join(xs)
        xs = sorted(monomial(m, c) for m, c in self.terms.items())
        return xs[0] if len(xs) == 1 else f"({' + '.join(xs)})" if xs else '<0>'


class Star:
    "The generator that stands for star(x)."
    def __init__(self, x): self.x = x
    def __eq__(self, other): return isinstance(other, Star) and self.x == other.x
    def __hash__(self): return hash((Star, self.x))
    def __repr__(self): return f'star({self.x})'


def _key(x):
    return (isinstance(x, bool), x)      # in Python, True == 1


_UNIT = ()
Free.zero = Free({})
Free.one = Free({_UNIT: 1})
