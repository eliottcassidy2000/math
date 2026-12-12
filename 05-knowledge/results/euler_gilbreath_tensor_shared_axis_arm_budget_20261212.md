# Minimum fills along one shared tensor axis

Take an even number of chordless hexagons or heptagons in binary pure-tensor charts with one common marked coordinate axis and disjoint private axis sets. Their contact flag is the same f. Puncture the contact in each arm; let N be the total number of remaining flags. The common axis has three flags f,g,h. A live arm admits a fill of its punctured boundary plus {g,h} using one triangle per punctured boundary flag, without using the seam triangle. Let b count the dead arms.

**The exact minimum is N+b+(b mod 2) in the whole ambient pure-tensor block, and every minimum fill stays in the union of the arm charts.** No claim is made for non-tensor parts of a comparison board at larger than the one-triangle-per-boundary bound.

## Lower bound and rigidity

Project to each arm by contracting every outside factor with an independent random binary linear functional sending the marked vector to 1. In each other factor a nonmarked value survives with probability one half. On formal incidence vectors this projection sends a triangle varying along a contracted coordinate to zero (two copies of the same word survive); if its varying coordinate stays, it projects to a single triangle or zero. Each projected arm retains its own punctured boundary off the seam; other arms project only to the seam. Discard the projected seam triangle when counting interior triangles. A projected chain needs at least the number of punctured boundary flags, since no triangle contains two. If it uses exactly that many, its remaining seam support is even by parity and has tensor sum f; the only possibility is {g,h}. A dead arm therefore requires at least one more interior triangle.

A private-coordinate triangle can contribute to the projected interior of at most one arm. A triangle parallel to the shared axis with nonmarked private contacts in k arms contributes to an expected at most k/2^(k-1) interior counts, bounded by one (zero for k=0). An outside marked-coordinate departure only decreases this expectation. Thus the total projected lower bound is N+b. Each triangle has odd boundary mass, so the parity of the fill is N. For the upper bound take a short seam fill on each live arm and a full original fill on each dead arm; add the shared line {f,g,h} iff b is odd.

At equality the projection counts allow a total loss of at most one from the unit charges. Any off-chart triangle not parallel to the shared axis loses at least one half, because at least one nonmarked factor outside its only target arm must survive, or it projects to no arm. An off-chart triangle parallel to the shared axis has three exterior flags at distinct shared symbols, and any cancellation requires three distinct off-chart triangles not parallel to that axis. This exceeds the available loss. Now at most two off-chart triangles remain. Each has two or more exterior flags, and two distinct coordinate lines can share only one flag, so these are also impossible.

## Counts

For an arm with N_i punctured flags, write q for the number of seam-free fills of B_i plus {g,h} at size N_i, d for the number of seam-free fills of B_i plus {f} at size N_i+1, and r for the number of seam-free fills of B_i plus {g,h} at size N_i+2. Here seam-free means the single triangle on the common axis is excluded.

- Hexagon: (q,d,r)=(1,2,6).
- Heptagon, marked in all three heavy slices: (2,4,10).
- Heptagon, marked in a thin slice of the selected axis: (3,3,7).
- Heptagon, marked in the heavy slice of the selected axis, but not the center: (0,6,12).

For even b, multiply q on live arms and d on dead ones. For odd b, first take this product with the seam triangle, then add each product obtained by changing one live q to d or one dead d to r, without the seam triangle. These exhaust possibilities because the additional triangle can land only on the seam or within one arm, reversing the seam parity in that arm.

## Core replay

The words use labels 0,1,2 for the three nonzero elements, with vector sum of any two distinct labels the third. A heptagon has one orbit on the 27-point core. This script checks all 28 marked-and-axis-oriented representatives with first axis shared; it joins half-banks of triangle subsets with the same formal XOR.

```python
from collections import Counter,defaultdict
from itertools import permutations,product

words=[''.join(x) for x in product('012',repeat=3)]
def bit(x): return 1<<int(x,3)
def mask(Q):
    x=0
    for q in Q: x^=bit(q)
    return x

seam={'000','100','200'}; T=[]
for k in range(3):
    for x in words:
        if x[k]=='0':
            R={x[:k]+c+x[k+1:] for c in '012'}
            if R!=seam: T.append(mask(R))

def bank(L):
    X=defaultdict(Counter)
    for j in range(1<<len(L)):
        s=0
        for i,t in enumerate(L):
            if (j>>i)&1: s^=t
        X[s][j.bit_count()]+=1
    return X

X=bank(T[:13]); Y=bank(T[13:])
def count(B,k):
    target=mask(B)
    return sum(c*Y.get(x^target,{}).get(k-w,0) for x,H in X.items() for w,c in H.items())

def port(B):
    n=len(B)
    return (count(B|{'100','200'},n),count(B|{'000'},n+1),count(B|{'100','200'},n+2))

def marked(R):
    out=set()
    for p in permutations(range(3)):
        for a in product(tuple(permutations('012')),repeat=3):
            B=frozenset(''.join(a[j][int(w[p[j]])] for j in range(3)) for w in R)
            if '000' in B: out.add(B-{'000'})
    return out

H=marked(('010','101','120','002','211','222'))
J=marked(('000','011','022','101','110','202','220'))
assert Counter(map(port,H))=={(1,2,6):8}
assert Counter(map(port,J))=={(2,4,10):4,(0,6,12):8,(3,3,7):16}
for B in J:
    loads=[1+sum(x[k]=='0' for x in B) for k in range(3)]
    assert port(B)==((2,4,10) if loads==[3,3,3] else (0,6,12) if loads[0]==3 else (3,3,7))
```
