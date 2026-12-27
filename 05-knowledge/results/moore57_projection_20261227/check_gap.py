"""Exact scalar estimates and fixed term on two shared four-branch charts."""
from fractions import Fraction as F
from pathlib import Path
import sys
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "moore57_six_20261227"))
import check_six as alt
import check_symmetric as sym

u, err, p = F(3, 10), F(1, 100), F(44, 100)
assert 2*u + 2*u*u + err == F(79, 100) < 1
assert p-p*p/5 > u + u*u + err/2
a, b = 1-p/5, 1+u/5
assert a*a-2*u*b > err and 2*a*a-2*u*b > 1+err
print("maxima above", a, "and at most", b, "all others below", p)
print("one and two routes exceed", a*a-2*u*b, 2*a*a-2*u*b)
z = F(3, 14)
minus, plus = [106*(F(1,5)+s*F(1,11))*z**4 for s in (-1,1)]
assert minus < F(25,1000) and plus < F(66,1000)
assert z + minus < u and plus < z
assert p+minus < F(1,2) < a-plus
assert F(1,56)-F(4,56*11)==F(1,88)
assert 0 < F(1,88)-F(36,55*64) < F(1,88)+F(12,5*64) < F(1,20)
print("row bounds at four steps, negative", minus, "positive", plus)


def control(name, m):
    # One common denominator for H_4. Use only the sparse walks in D.
    adj = [[56*j+m[i,j][x]-8 for j in range(4) if i != j]
           for i in range(4) for x in range(56)]
    def step(v):
        return [sum(v[k] for k in row) for row in adj]
    def row(i):
        v = [int(j == i) for j in range(224)]
        y = [0]*224
        for _ in range(4):
            w = step(v)
            y = [56*a + 7*b - c for a,b,c in zip(y,v,w)]
            v = [a+b for a,b in zip(w,step(w))]
        assert [8*a+b for a,b in zip(y,step(y))] == [
            (j == i)*56**4 - q for j,q in enumerate(v)]
        return y
    H = [row(i) for i in range(224)]
    contacts = [tuple(56*i+m[t,i][x]-8 for i in range(4))
                for t in range(4,57) for x in range(56)]
    # Count all directed candidate pairs using repeated four-contact sums.
    eligible = 0
    totals = Counter()
    for x, slots in enumerate(contacts):
        forbidden = set(slots).union(*(adj[k] for k in slots))
        assert len(forbidden)==16
        v = [sum(col) for col in zip(*(H[k] for k in slots))]
        assert sum(v)*11 == 4*(56**4-12**4)
        hits = 0
        for y,(i,j,k,l) in enumerate(contacts):
            if x//56==y//56 or i in forbidden or j in forbidden or k in forbidden or l in forbidden:
                continue
            hits += 1
            value = v[i]+v[j]+v[k]+v[l]
            totals[value] += 1
        eligible += hits
    assert eligible == sum(totals.values()) and all(n%2==0 for n in totals.values())
    print(name, "eligible unordered pairs", eligible//2, "distinct truncated offsets",
          len(totals), "range", *(F(1,88)+F(w,56**4) for w in (min(totals),max(totals))))
    assert min(totals)*88 > -56**4 and 20*(88*max(totals)+56**4)<88*56**4


control("A56", alt.chart(alt.example()))
control("S56", sym.build())
