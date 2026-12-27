"""Word symmetries, binary Pascal shifts, and the two exceptional cycle readings."""
from collections import Counter, defaultdict
from pathlib import Path
from math import comb

M=4473
def add(v,w):
    return tuple((i+j)%M for i,j in zip(v,w))
def neg(v):
    return tuple(-i%M for i in v)
def step(v):
    a,b=v
    return pow(20,-1,M)*(25*a-225*b)%M,pow(20,-1,M)*(-a+25*b)%M
def rev(v,n):
    a,b=v
    w=a,-b%M
    for _ in range(n-1):
        w=step(w)
    return w

v=[(M-2,0)]
for i in range(630):
    v.append(step(v[-1]))
assert [k for k in range(1,631) if v[k][1]==0]==[315,630]
assert v[630]==v[0]
print("scalar halfway",pow(2,315,M),pow(2,315,63),pow(2,315,71))
holes={tuple(map(int,row.split()[1:])) for row in
       (Path(__file__).parent/'../moore57_projection_20261227/plane.out').read_text().splitlines()
       if row.startswith("missing ")}
full=(0,0)
for d in v[:29]:
    full=add(full,d)

def orbit(w):
    r=rev(w,29)
    return frozenset([w,r,add(full,neg(w)),add(full,neg(r))])
orbits={orbit(w) for w in holes}
assert set.union(*map(set,orbits))==holes
print("29 holes, orbit sizes and counts",len(holes),sorted(Counter(map(len,orbits)).items()))
print("fixed by reverse, complement, product",
      sum(w==rev(w,29) for w in holes),sum(w==add(full,neg(w)) for w in holes),
      sum(w==add(full,neg(rev(w,29))) for w in holes))
print("hole multiplicity, number of projected pairs",
      sorted(Counter(Counter((a,b%(M//3)) for a,b in holes).values()).items()))

def halves(start,n):
    def walk(i,w,mask):
        if i>=n:
            yield w,mask
            return
        yield from walk(i+1,w,mask)
        yield from walk(i+2,add(w,v[start+i]),mask|(1<<i))
    return list(walk(0,(0,0),0))

left=halves(0,21)
for n in [42,43]:
    right=defaultdict(list)
    for w,mask in halves(21,n-21):
        right[w].append(mask)
    for target in [(1143,3291),(3213,4146)]:
        hits=[]
        for w,mask in left:
            for high in right.get(add(target,neg(w)),()):
                u=mask+(high<<21)
                if not (u & (u>>1)):
                    hits.append(u)
        cyclic=[u for u in hits if not(u & (u>>(n-1)))]
        assert hits and (bool(cyclic)==(n==43))
        print(n,target,"reverse at 42",rev(target,42),"open, closed",len(hits),len(cyclic),
              "first word",format(min(cyclic or hits),f"0{n}b"))
assert len(left)==28657
for length in range(1,66):
    row=[comb(length-1,i)%2 for i in range(length)]
    assert all(bit==(i & (length-1)==i) for i,bit in enumerate(row))
