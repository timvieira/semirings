import math

import numpy as np
from . import base


_NUMBER = (int, float, np.number)


class Infinity(np.float64):
    """An infinite float for which zero times infinity is zero, as the semiring laws ask.

    For ordinary floats, `0.0 * inf` is `nan`.  Finite elements of `Float` stay ordinary floats.
    """

    def __mul__(self, other):
        if not isinstance(other, _NUMBER): return NotImplemented      # NumPy would make an array of it
        return 0.0 if other == 0 else _element(np.float64.__mul__(self, other))

    # Python asks the right operand first if its class is a subclass of the left one's, and
    # `np.float64` is a subclass of `float`.
    __rmul__ = __mul__

    def __add__(self, other):
        if not isinstance(other, _NUMBER): return NotImplemented
        return _element(np.float64.__add__(self, other))

    __radd__ = __add__

    def __neg__(self): return Infinity(np.float64.__neg__(self))

    def __repr__(self): return repr(float(self))

    def __reduce__(self): return (Infinity, (float(self),))


def _element(x):
    "The element of `Float` for the number `x`."
    return Infinity(x) if isinstance(x, (float, np.floating)) and math.isinf(x) else x


class Float(base.Semiring):
    """Real numbers with infinity.  The elements are Python floats, and `Float.inf` is infinity.

    An infinite value that was not made here, such as `float('inf')`, has to go through `lift`."""

    def __init__(self):
        assert False, 'should never be called'

    zero = 0.0
    one = 1.0
    inf = Infinity('inf')

    def approx_zero(x):
        return abs(x) < 1e-7   # XXX: YUCKY MAGIC NUMBER

    @classmethod
    def lift(cls, x, _):
        return _element(x)

    @staticmethod
    def star(x):
        if x == 1 or x == Float.inf: return Float.inf
        return 1/(1-x)

    @classmethod
    def multiplicity(cls,x,m):
        return _element(x) * _element(m)

    def metric(self, other):
        # Equal values are distance 0, including ±inf. Otherwise, the standard
        # formula `|a - b| / max(1, |a|, |b|)` produces nan when either
        # argument is infinite (∞ - ∞ = nan), which fails downstream
        # convergence checks like `metric <= 1e-8`. Special-case the infinite
        # branch to return 1.0 — non-zero, comparable, and consistent with
        # the formula's normalized range.
        if self == other: return 0.0
        if math.isinf(self) or math.isinf(other): return 1.0
        return abs(self - other) / max(1, abs(self), abs(other))
