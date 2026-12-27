"""Classify six-vertex tournament colors and their spectral constraints."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, combinations_with_replacement

V = range(6)
edges = list(combinations(V,2))
masks = {(x,y):1<<i for i,(x,y) in enumerate(edges)}
full = (1<<15)-1


def arc(t,x,y):
    return bool(t & masks[x,y]) if x<y else not bool(t & masks[y,x])


def orbit(t):
    return {sum(1<<i for i,(x,y) in enumerate(edges) if arc(t,p[x],p[y]))
            for p in permutations(V)}


def score(t):
    c, triangles = 0,set()
    for n in (3,5):
        for subset in combinations(V,n):
            for rest in permutations(subset[1:]):
                cycle = (subset[0],)+rest
                if all(arc(t,cycle[i-1],cycle[i]) for i in range(n)):
                    c += 1
                    if n==3:
                        triangles.add(sum(1<<i for i in cycle))
    return c, sum(63-i in triangles for i in triangles)//2


def strong(t):
    return not any(all(arc(t,x,y) for x in S for y in V if y not in S)
                   for k in range(1,6) for S in combinations(V,k))


def H(z):
    return sum(c*2**j for j,c in enumerate(z))


def read(z,u=56):
    return sum(c*u**j for j,c in enumerate(z))%71


def carry(z):
    c = z+(0,0)
    return (1,c[1]//2+c[2])+z[3:]


def mul(a,b):
    r = [0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            r[i+j]+=v*w
    while r[-1]==0:
        r.pop()
    return tuple(r)


bank = {}
unused = set(range(full+1))
while unused:
    t=min(unused)
    o=orbit(t)
    assert unused>=o
    unused-=o
    a,b=score(t)
    bank[t]=((1,a,b),strong(t),(full-t in o))
assert len(bank)==56
print("strong,self-converse", sorted(Counter((s,c) for _,s,c in bank.values()).items()))
poly = Counter(z for z,s,c in bank.values())
print("H, c1, c2, multiplicity, least representative, carried H")
for z in sorted(poly,key=lambda z:(H(z),z)):
    print(H(z),*z[1:],poly[z],min(t for t,(p,_,_) in bank.items() if z==p),H(carry(z)))
print("H,Z,marked signatures",len({H(z) for z in poly}),len(poly),len({(H(z),read(z)) for z in poly}))
print("R outputs missing at six",sorted({carry(z)[1] for z in poly if carry(z)+(0,) not in poly}))


def collision():
    for k in range(1,5):
        seen={}
        for factors in combinations_with_replacement(sorted(poly),k):
            p=(1,)
            for z in factors:
                p=mul(p,z)
            mark=H(p),read(p)
            if mark in seen and read(carry(p))!=read(carry(seen[mark][0])):
                print("carry ambiguity",k,mark)
                for w,U in (seen[mark], (p,factors)):
                    print(U,w,carry(w),read(carry(w)))
                return
            seen[mark]=p,factors

collision()

def cheapest(n,t):
    q,r=divmod(t,n)
    return q*q*n+(2*q+1)*r


def largest(a):
    p=57*a
    if a==56:
        return p*28
    for e in range(p*28,-1,-1):
        if cheapest(p,2*e)+cheapest(3192-p,56*p-2*e)<=p*(56+56*a)-2*e:
            return e


def defect(label,sizes):
    assert sum(sizes)==56
    print(label,sorted(sizes),89376-sum(largest(a) for a in sizes))

defect("same class",[1]*56)
defect("same H",Counter(H(z) for z,s,c in bank.values()).values())
defect("same Z",poly.values())
defect("same carry",Counter(carry(z) for z,s,c in bank.values()).values())
defect("same Z multiplicity",[a*n for a,n in Counter(poly.values()).items()])
defect("strong",[35,21])
defect("self converse",[12,44])
defect("H>=9",[8,48])
print("fixed by converse among the 48 large heights",sum(c and H(z)>=9 for z,s,c in bank.values()))
print("multiplicities of formal output with H=7,21", Counter(H(carry(z)) for z,s,c in bank.values() if H(carry(z)) in [7,21]))
assert (56**2+56+3)%71==0

defect("29-hole orbits plus neutral",[2]*8+[4]*8+[8])
defect("orbit size only",[16,32,8])
defect("converse orbits",[1]*12+[2]*22)
defect("forbidden output",[8,3,45])
defect("forbidden vs allowed",[11,45])
defect("signature and converse fixed",Counter((z,c) for z,s,c in bank.values()).values())
# Test all 6-tournament masks under one or two factors. Track (H,reading) collisions on Z.
for k in [1,2]:
    grouped=defaultdict(set)
    for factors in combinations_with_replacement(sorted(poly),k):
        p=(1,)
        for z in factors:
            p=mul(p,z)
        grouped[H(p),read(p)].add(p)
    print(k,"different products and signatures",sum(map(len,grouped.values())),len(grouped))

defect("Ferrers cut",[21,13,22])
for label,sizes in [("Z",list(poly.values())),("converse fixed",[12,44]),
                    ("carry possible",[11,45]),("hole orbits",[2]*8+[4]*8+[8]),
                    ("Ferrers cut",[21,13,22])]:
    print("star",label,28*(56**2-sum(a*a for a in sizes)))
