from . import base


class MinTimes(base.Semiring):

    def __init__(self, cost, d=None):
        self.cost = cost
        self.d = d

    def __repr__(self):
        return f'MinTimes({self.cost}, {self.d})'

    def __eq__(self, other):
        return isinstance(other, MinTimes) and self.cost == other.cost

    def __hash__(self):
        return hash(self.cost)

    def metric(self, other):
        return abs(self.cost - other.cost) / max(1, abs(self.cost), abs(other.cost))

    def __lt__(self, other):
        return isinstance(other, MinTimes) and self.cost < other.cost

    def __add__(self, other):
        return min(self, other)

    def __mul__(self, other):
        if other is one: return self
        if self is one: return other
        if self.cost == zero.cost or other.cost == zero.cost: return zero
        return MinTimes(self.cost * other.cost, (self.d, other.d))

    @classmethod
    def multiplicity(cls,x,m):
        if m > 0:
            return x
        else:
            return cls.zero

    def star(self):
        if self.cost < 0: return MinTimes(float('-inf'), None)
        if self.cost < 1: return MinTimes(0, None)             # the limit of ever smaller products
        return self.one + self


MinTimes.zero = zero = MinTimes(float('inf'), None)
MinTimes.one = one = MinTimes(1, ())
