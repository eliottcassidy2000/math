"""Determine the complete direction language for live tripling carries."""
from collections import Counter
from itertools import product
from fractions import Fraction


def direction_language():
    states = [c for c in product(range(4),repeat=4) if sum(c)%2==0]
    index = {c:i for i,c in enumerate(states)}
    letters = [(0,a,b,a^b) for a,b in product((0,1),repeat=2)]
    transitions = []
    for c in states:
        row = []
        for e in letters:
            subset = 0
            for flip in (0,1):
                d = tuple((u+3*(v^flip))//2 for u,v in zip(c,e))
                if d in index:
                    subset |= 1<<index[d]
            row.append(subset)
        transitions.append(row)

    def step(subset, j):
        result = 0
        while subset:
            bit = subset & -subset
            subset -= bit
            result |= transitions[bit.bit_length()-1][j]
        return result

    full = (1<<len(states))-1
    machine = {}
    stack = [full]
    while stack:
        s = stack.pop()
        if s not in machine:
            machine[s] = [step(s,j) for j in range(4)]
            stack.extend(machine[s])
    assert len(machine)==172
    s = full
    for j, expected in enumerate((40,18,8,0)):
        s = machine[s][j]
        assert s.bit_count()==expected
    mass = Counter({full:1})
    counts = []
    for _ in range(181):
        counts.append(sum(mass.values()))
        new = Counter()
        for s,m in mass.items():
            for dest in machine[s]:
                if dest: new[dest] += m
        mass = new
    den = [1,-5,0,26,-20,-24,16]
    num = [1,-1,-4,10,-4,-4,-48,24,96]
    for n in range(181):
        assert sum(a*counts[n-i] for i,a in enumerate(den) if i<=n) == (
            num[n] if n<len(num) else 0)
    print('172 subsets; forbidden word 0123; exact language certificate passed')


def fixed_error():
    from interlaced_planes import parity
    for h,expected in zip(range(5,9), [Fraction(21,8),Fraction(51,32),
                                        Fraction(33,32),Fraction(345,512)]):
        n=1<<h
        f=parity(h)
        a=[(3*x+8)%n for x in range(n)]
        count=0
        for d in range(n):
            joint=Counter((f[x]^f[x^d],a[x]^a[x^d]) for x in range(n))
            count+=sum(v*joint[u^16,t] for (u,t),v in joint.items())
        assert Fraction(count,n*n)==expected
        print(h,'joint normalized output-error-16 mass',expected)


if __name__=='__main__':
    direction_language()
    fixed_error()
