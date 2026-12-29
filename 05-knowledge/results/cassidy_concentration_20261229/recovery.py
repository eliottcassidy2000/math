"""Exact support, moment and capacity certificates, with no graph assumed to exist."""
from collections import Counter
from itertools import product
from math import gcd

shell = Counter(sum(x*x for x in v) for v in product(range(-8,9), repeat=3))
sizes = [shell[n] for n in range(1,81) if shell[n]]
freq = Counter(sizes)
assert len(sizes) == 68 and sum(sizes)==2968 and max(sizes)==120
assert sorted((n, shell[n]) for n in range(1,81) if shell[n] and shell[n]%7==0)==[(50,84),(75,56)]
print("Shell sizes and multiplicities:", sorted(freq.items()))
assert min(u*(109-2*u) for u in range(11,43))==957 > 6*158
assert 4*13<56 and min(t*(56-t) for t in range(3,14))==159
assert sum(s//37 for s in sizes)==44

def passes(a,b,c):
    # For nonnegative weights the last variable can always take its maximum.
    choices = {s: [(i,j,(s-i*a-j*b)//c) for i in range(s//a+1)
                   for j in range((s-i*a)//b+1)] for s in freq}
    def fails(u,v,w):
        return sum(freq[s]*max(u*i+v*j+w*k for i,j,k in choices[s]) for s in freq)<52*(u+v+w)
    if any(fails(*uvw) for uvw in product([0,a],[0,b],[0,c])):
        return False
    return not any(fails(*uvw) for uvw in product(range(12),repeat=3))

triples = [(a,b,56-a-b) for a in range(1,19) for b in range(a,28) if b<=56-a-b<=36]
survive = [t for t in triples if passes(*t)]
assert survive == [(8,12,36)]
print("Sorted three-group sizes not rejected among", len(triples), "triples:",survive)

def pairs(d,t):
    q,r=divmod(t,d)
    return q*(t-d+r)

def bounds(t,c):
    def cap(d):
        return max(j*d*(c-j*d) for j in range(c+1))
    cost=[cap(t//gcd(s,t)) for s in sizes]
    gain=t*(52*c-t-51)+pairs(53,t)+4*pairs(56,t)-sum(s*w for s,w in zip(sizes,cost))
    items=sorted([s*(cap(1)-w) for s,w in zip(sizes,cost)], reverse=True)
    return (gain+cap(1)-1)//cap(1), next(j for j in range(69) if sum(items[:j])>=gain)

for t,c,rows,classes in [(30,3,915,11),(54,3,1324,16),(56,5,1289,15),
                         (84,5,1658,23),(120,5,1723,25),(72,3,695,7)]:
    result=bounds(t,c)
    assert result==(rows,classes)
    print("Unsplit size, c, split vertices, split shells:", t,c,*result)

other = sorted([s for s in sizes if s%7], reverse=True)
num = 6*52*140-140*139+pairs(53,140)+4*pairs(56,140)-9*140
assert num==24098 and 2*((num+23)//24)==2010 and sum(other[:29])==1974
print("If both 50 and 75 are unsplit: at least 2010 vertices in at least 30 split shells.")
