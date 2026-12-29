"""The free semiring, and the homomorphisms out of it."""
import math
import random
from collections import defaultdict
from weakref import WeakValueDictionary

from semirings.base import Semiring

_P = 2**127 - 1                         # a prime
_random = random.Random(0)
_number = defaultdict(lambda: _random.randrange(2, _P))        # generator -> its image in the field, see `metric`


class Free(Semiring):
    """The free semiring.  No generator has a meaning, not even the numbers 0 and 1.  So 2 * 3 is not 6.

    What makes it free: each map from the generators to a semiring S extends to exactly one homomorphism to S, which is
    `value.map(S, f)`.  So we can compute first, and choose the semiring later.

    A value is written as a sum of products, with a natural number or infinity in front of each.  A factor is
    a generator, a star, or another value in parentheses.  Products keep their order.  Nothing is multiplied out, and equal parts are
    shared, so values stay small.

    A value has many such forms.  `==` compares the form, so it can miss that two values are equal, but not the other
    way around.  `metric` compares the values, up to the order of the factors.

    How to read a value:   2*0.5 + 2#0.3 + (3 + 4)^*     2#x is x + x.   x^* is the star of x.   () is one."""

    omega_continuous = False     # x = 1 + x x has no solution here

    _all = WeakValueDictionary()          # each form exists once, so `==` is `is`

    def __new__(cls, terms):
        terms = {m: c for m, c in terms.items() if c}                 # product -> count
        key = frozenset(terms.items())
        self = cls._all.get(key)
        if self is None:
            self = object.__new__(cls)
            self.terms = terms
            # The value without the generators.  Only if this is zero does the star have finite counts.
            self.constant = sum(c * math.prod(x.constant for x in m) for m, c in terms.items() if all(x.constant for x in m))
            self.finite = all(c != math.inf and all(x.finite for x in m) for m, c in terms.items())
            self.number = 0
            for m, c in terms.items():
                if c == math.inf: c = _number['inf']
                for x in m: c = c * x.number % _P
                self.number = (self.number + c) % _P
            cls._all[key] = self
        return self

    def __reduce__(self): return (Free, (self.terms,))
    def __copy__(self): return self
    def __deepcopy__(self, _): return self

    @classmethod
    def lift(cls, x, *_):
        return x if isinstance(x, cls) else cls({(Generator(x),): 1})

    def __add__(self, other):
        if not isinstance(other, Free): return NotImplemented
        out = defaultdict(int, self.terms)
        for m, c in other.terms.items(): out[m] += c
        return Free(out)

    def __mul__(self, other):
        if not isinstance(other, Free): return NotImplemented
        if not self.terms or not other.terms: return self.zero
        if self is self.one: return other
        if other is self.one: return self
        (m, a), (n, b) = self._one_product(), other._one_product()
        return Free({m + n: a * b})

    def _one_product(self):
        if len(self.terms) == 1:
            [(m, c)] = self.terms.items()
            if len(m) <= 8: return m, c           # a longer one is worth sharing: x*x*b would copy it twice
        return (Group(self),), 1

    @classmethod
    def multiplicity(cls, x, m):
        if m == 0 or not x.terms: return cls.zero
        if m == 1: return x
        k, c = x._one_product()
        return cls({k: c * m})

    def star(self):
        if not self.terms: return self.one
        if set(self.terms) == {()}: return self.multiple(math.inf)
        return Free({(Star(self),): 1})

    def map(self, S, f=None):
        "The homomorphism to the semiring `S` that sends each generator `x` to `f(x)`."
        if f is None: f = S.lift
        done = {}
        def value(v):
            return S.sum(S.multiplicity(S.product(f(x.x) if isinstance(x, Generator) else done[x] for x in m), c)
                         for m, c in v.terms.items())
        for x in self.factors():
            done[x] = S.star(value(x.x)) if isinstance(x, Star) else value(x.x)
        return value(self)

    def factors(self):
        "Each star and each group that occurs as a factor, once, and after its own parts."
        def parts(v): return iter([x for m in v.terms for x in m if not isinstance(x, Generator)])
        done = {}; stack = [(None, parts(self))]        # not recursive, since values can be deep
        while stack:
            x, todo = stack[-1]
            y = next((y for y in todo if y not in done), None)
            if y is not None:
                stack.append((y, parts(y.x)))
            else:
                stack.pop()
                if x is not None: done[x] = True
        return list(done)

    def __eq__(self, other): return self is other
    __hash__ = object.__hash__

    def __lt__(self, other):       # an arbitrary order
        return self.number < other.number

    def metric(self, other):
        """0 if the values are equal, up to the order of the factors, and infinity otherwise.

        Values with finite counts are power series, and those are part of a field, where star(x) = 1/(1-x).  To compare two
        of them, replace each generator by a random number modulo a large prime.  Equal values always give the same number.
        Different ones do too with a chance of about (size of the values) / 10^38.  With an infinite count, there is
        no such field, and this compares only the form."""
        return 0 if self is other or self.finite and other.finite and self.number == other.number else math.inf

    def __repr__(self):
        return self.show()

    def show(self, name={}):
        "The value as text.  `name` can give names to factors."
        return ' + '.join(_product(m, c, name) for m, c in self.terms.items()) or '0#()'


def _product(m, c, name):
    out = '' if c == 1 else '∞#' if c == math.inf else f'{c}#'
    if not m: return out + '()'
    xs = [name.get(x) or x.show(name) for x in m]
    return out + ''.join(x if i == 0 else ' * ' + x if xs[i-1].endswith('^*') else '*' + x for i, x in enumerate(xs))


class _Factor:
    def __eq__(self, other): return type(self) is type(other) and self.x == other.x
    def __hash__(self): return hash((type(self), self.x))
    def __repr__(self): return self.show({})


class Generator(_Factor):
    constant = 0
    finite = True
    def __init__(self, x):
        self.x = x
        self.key = (isinstance(x, bool), x)          # in Python, True == 1
        self.number = _number[self.key]
    def __eq__(self, other): return isinstance(other, Generator) and self.key == other.key
    def __hash__(self): return hash(self.key)
    def show(self, name):
        if isinstance(self.x, bool): return str(self.x).lower()
        if isinstance(self.x, float) and self.x == math.inf: return '∞'
        return '"%s"' % self.x.replace('"', '\\"') if isinstance(self.x, str) else str(self.x)


class Group(_Factor):
    "A value in parentheses, as a factor: a sum, or a long product."
    def __init__(self, x):
        self.x = x
        self.constant, self.finite, self.number = x.constant, x.finite, x.number
    def show(self, name): return f'({self.x.show(name)})'


class Star(_Factor):
    def __init__(self, x):
        self.x = x
        self.constant = math.inf if x.constant else 1
        self.finite = x.finite and not x.constant
        self.number = pow(1 - x.number, -1, _P) if (1 - x.number) % _P else 0
    def show(self, name):
        s = self.x.show(name)
        [(m, c), *more] = self.x.terms.items()
        simple = not more and c == 1 and len(m) == 1 and not s.startswith('-')
        return f'{s}^*' if simple else f'({s})^*'


Free.zero = Free({})
Free.one = Free({(): 1})
