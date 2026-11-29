from fractions import Fraction as F
from itertools import product, permutations
from math import lcm

def fractran(x,program):
    for f in program:
        if x%f.denominator==0:return x//f.denominator*f.numerator
    return None

def finite_example():
    # Gauge moved the one exchange to the last edge of 15 -> 31 -> 19.
    prime=(5,7,11);sheet=(2,3);eps=(0,0,1)
    program=tuple(F(a,b) for a,b in [(7,5),(11,7),(15,22),(10,33)])
    M=lcm(*(f.denominator for f in program))
    assert M==2310
    def lift(i,s):return ((i+1)%3,s^eps[i])
    code=lambda i,s:prime[i]*sheet[s]
    def local(x):
        # Each cell receives the token channels of its left neighbour.
        return tuple(tuple(x[(i-1)%3][s^eps[(i-1)%3]] for s in (0,1)) for i in range(3))
    def unit(i,s):return tuple(tuple(int((i,s)==(j,t)) for t in (0,1)) for j in range(3))
    trace=[];i=s=0
    for _ in range(6):
        x=code(i,s);j,t=lift(i,s)
        assert local(unit(i,s))==unit(j,t)
        branch=next(f for f in program if (x%M)%f.denominator==0)
        assert fractran(x+M,program)==fractran(x,program)+M*branch
        assert fractran(x,program)==code(j,t)
        trace.append(x);i,s=j,t
    assert (i,s)==(0,0) and trace==[10,14,22,15,21,33]
    print('black metagraph trace in arithmetic:', trace+[trace[0]])

def T(n):
    return (3*n+1)//2 if n&1 else n//2

def compiler():
    A,B,E0,E1,O0,O1=(5,7,11,13,17,19)
    pairs=[(B,2*A),(E0,A),(3*A,2*B),(4*O0,B)]
    for f,g,r in ((E0,E1,2),(E1,E0,2),(O0,O1,8),(O1,O0,8)):
        pairs.extend(((r*g,3*f),(A,f)))
    program=tuple(F(a,b) for a,b in pairs)
    assert len(program)==12 and len(set(program))==12
    for n in range(1,257):
        x=A*2**n;steps=0
        while True:
            x=fractran(x,program);steps+=1
            assert x is not None and steps<=3*(n//2)+4
            if x%A==0 and x%3:
                assert x==A*2**T(n) and steps==3*(n//2)+2+(n%2)
                break
    print('12 FRACTRAN fractions: exact positive Collatz shortcut returns on n=1..256 passed')

def parity():
    def constants(w):
        a,c,d=1,0,1
        for x in w:
            b=3 if x else 1
            a,c,d=b*a,b*c+x*d,2*d
        return a,c,d
    for k in range(1,11):
        candidates=0
        for w in product((0,1),repeat=k):
            v=w+tuple(1-x for x in w)
            a,c,d=constants(v)
            r=F(c,d-a)
            assert a==3**k and d==4**k
            x=r
            for want in v:
                assert x.denominator%2==1 and x.numerator%2==want
                x=((3*x+1) if want else x)/2
            assert x==r
            candidates+=r.denominator==1 and r>0
        assert candidates==2*(k%2)
    print('parity-complement candidates: exactly 2 positive-integer lifts for odd k, 0 for even k')

def small_tournament():
    # A directed triangle; nilpotent mask graph check against permutations.
    rows=[{1},{2},{0}];n=len(rows)
    paths={(1<<i,i):1 for i in range(n)}
    for _ in range(n-1):
        ext={}
        for (S,v),count in paths.items():
            for u in rows[v]:
                if S>>u&1:continue
                q=(S|1<<u,u);ext[q]=ext.get(q,0)+count
        paths=ext
    assert sum(paths.values())==sum(all(b in rows[a] for a,b in zip(p,p[1:]))
                                    for p in permutations(range(n)))==3

if __name__=='__main__':
    finite_example();compiler();parity();small_tournament()
