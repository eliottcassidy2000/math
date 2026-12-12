"""Evaluate the exact generating series of the two synchronized stopping events."""
from collections import Counter
from fractions import Fraction
from functools import cache

COLUMNS = tuple(e for e in range(16) if e.bit_count()%2 == 0)


class StoppingSeries:
    def __init__(self, weight, center, other_weight, other_center):
        self.weight = weight
        self.common_den = 3**max(0,weight-other_weight)
        self.primary = tuple(3**(weight-k-1) for k in range(weight))
        self.other = tuple(3**(max(weight,other_weight)-k-1) for k in range(weight))
        self.initial = (((0,center,self.common_den*other_center),)*4,False)

    @cache
    def step(self, state, column):
        corners, failed = state
        new = []
        raw_xor = other_xor = 0
        for i,(m,a,b) in enumerate(corners):
            e = (column >> i) & 1
            if e:
                if m == self.weight:
                    return None
                a -= self.primary[m]
                b -= self.other[m]
            bit, other_bit = a%2, b%2
            raw_xor ^= bit
            other_xor ^= other_bit
            new.append((m+e,(a-bit)//2,(b-self.common_den*other_bit)//2))
        if raw_xor:
            return None
        return tuple(sorted(new)), bool(failed or other_xor)

    def terminal(self, state):
        corners, failed = state
        if any(m < self.weight for m,_,_ in corners):
            return None
        return int(failed and all(a == -1 for _,a,_ in corners))

    def coefficients(self, last):
        states = Counter({self.initial:1})
        for width in range(1,last+1):
            next_states = Counter()
            finished = 0
            for state, n in states.items():
                for col in COLUMNS:
                    target = self.step(state,col)
                    if target is None:
                        continue
                    value = self.terminal(target)
                    if value is None:
                        next_states[target] += n
                    else:
                        finished += n*value
            states = next_states
            yield width,finished

    def value(self, z):
        # Every nonzero column increases total weight. Only zero columns can cycle.
        @cache
        def evaluate(state):
            if state is None:
                return Fraction()
            terminal = self.terminal(state)
            if terminal is not None:
                return Fraction(terminal)
            visits = {}
            terms = []
            cursor = state
            while cursor is not None and cursor not in visits:
                visits[cursor] = len(terms)
                terms.append(z*sum(evaluate(self.step(cursor,c)) for c in COLUMNS if c))
                cursor = self.step(cursor,0)
            if cursor is None:
                return sum(z**i*v for i,v in enumerate(terms))
            begin = visits[cursor]
            prefix = sum(z**i*v for i,v in enumerate(terms[:begin]))
            cycle = sum(z**i*v for i,v in enumerate(terms[begin:]))
            return prefix+z**begin*cycle/(1-z**(len(terms)-begin))
        return evaluate(self.initial)


if __name__ == '__main__':
    totals = []
    for j,z,k,t in ((2,2,3,14),(3,14,2,2)):
        series = StoppingSeries(j,z,k,t)
        print('counts',j,[(h,n//24) for h,n in series.coefficients(14) if n])
        total = series.value(Fraction(1,4))
        print('sum',j,total,float(total),flush=True)
        totals.append(total)
    print('net',totals[0]-totals[1],float(totals[0]-totals[1]))

    # Coefficients after multiplying the unordered series by (1-z)^(2j-1).
    # The zero-run degree bound in SYNCHRONIZED-STOPS.md makes 73 terms sufficient.
    from math import comb
    for j,z,k,t in ((2,2,3,14),(3,14,2,2)):
        coefficients = [0]+[n//24 for _,n in StoppingSeries(j,z,k,t).coefficients(74)]
        degree = 2*j-1
        numerator = [sum((-1)**i*comb(degree,i)*coefficients[r-i]
                         for i in range(min(degree,r)+1)) for r in range(75)]
        print('numerator over (1-z)^',degree,[(r,n) for r,n in enumerate(numerator) if n])
