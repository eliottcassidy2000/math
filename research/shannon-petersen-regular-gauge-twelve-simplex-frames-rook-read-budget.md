# Recovering the six hidden-coordinate gauges and their six outer gauges

This is an extension of [Euler's signed triple register](euler-five-cube-slab-petersen-two-graph-and-tower.md), not merely its group count. Fix a Petersen gauge, label the ten vertices by 2-subsets of {0,1,2,3,4}, and let A be its adjacency matrix (disjointness). Set S=J-I-2A. The strongly regular parameters (10,3,0,1) give A²=2I-A+J, and hence S²=9I. A change of representatives is S -> D S D with diagonal signs d. Up to simultaneous negation d has nine independent bits. We seek every gauge whose negative-edge graph is regular.

## Exact twelve gauges, two orthogonal simplex frames

A regular switched graph corresponds to S d = c d for an eigenvalue c=±3. For c=3 it is a cubic graph. Let U={i:d_i=-1}, replace U by its complement to ensure k=|U|<=5. The eigen-equation gives the number of neighbors in U as k/2 outside U and (k-4)/2 inside. Hence k=0 or 4 (k=2 is impossible). The size-four cases are independent sets, which here are precisely the five stars of K5 (four pairwise intersecting 2-subsets must share one element). This gives six gauges up to sign. They are exactly the six choices of hidden coordinate in the hypersimplex.

For c=-3 the analogous neighbor counts are (k-3)/2 outside and (k-1)/2 inside. k=1,3 are impossible (negative count or 3 vertices of degree 1); k=5 is possible precisely when U is an induced pentagon. Its complement is another pentagon, with a perfect matching between them. Petersen has 12 pentagons: by walking along a fixed oriented 2-path there are two 5-cycle continuations, and there are 10*3*2 oriented 2-paths, each pentagon accounting for ten. Thus there are six complementary pentagon choices up to simultaneous sign. Their switched graphs are 6-regular, the complements of Petersen by the sign-reversing permutation in Euler's theorem. The two sets are orthogonal coordinatewise cross: any +3 eigenvector is orthogonal to any -3 eigenvector.

More strongly, choose the all-positive vector for the first gauge and the negatives of the five single-star flips for the other five. Their mutual dot products are -2 and norms squared 10, so these are the vertices of a regular 5-simplex spanning the +3 eigenspace. The signed permutation supplied by the global triple reversal exchanges the two eigenspaces, giving a second regular 5-simplex. Thus a pair of mutually orthogonal simplex frames is hidden in a ten-dimensional binary gauge model. If D_+ is the matrix with the first six vectors as columns, then D_+ D_+^t=12 P_+, where P_+ is the orthogonal projector onto that eigenspace. The entire signed edge register is reconstructed by S=(1/2)D_+D_+^t-3I. This is an exact relational second-moment law of the six charts. All twelve projective gauge states are available from the triple register, but they should not be confused with arbitrary switching gauges.

## Exact reading budget, with a fixed reference gauge bit

Normalize d at vertex {0,1} to +1 (thus each of the nine remaining bits is a relative read). For a fixed set of physically read sites, one can identify which of the 12 regular gauges was chosen in exactly *five* reads in the no-error case and *eight* reads when one read may be wrong. Two erroneous reads cannot always be corrected even with all nine. There are exactly 108 five-site identifying banks and all nine eight-site one-error banks work. Here is a finite proof certificate, listing all 512 masks and their pairwise differences, then checking the read condition (distance at least 2e+1):

```python
from itertools import combinations
P=list(combinations(range(5),2))
S=[[0 if x==y else (-1 if set(x).isdisjoint(y) else 1) for y in P] for x in P]
G=[]
for mask in range(512):
    d=[1]+[1-2*((mask>>k)&1) for k in range(9)]
    w=[sum(a*b for a,b in zip(row,d)) for row in S]
    if any(w==[c*z for z in d] for c in (3,-3)):
        G.append(mask)
assert G==[0,110,117,158,179,201,285,299,338,420,455,504]
dif={a^b for a,b in combinations(G,2)}
D={j:{d for d in dif if d.bit_count()==j} for j in (4,5,6)}
assert [len(D[j]) for j in (4,5,6)]==[18,36,12]
for e,expected in [(0,(5,108)),(1,(8,9))]:
    good=[m for m in range(512) if all((m&d).bit_count()>=2*e+1 for d in dif)]
    k=min(m.bit_count() for m in good)
    assert (k,sum(m.bit_count()==k for m in good))==expected
assert not any(all((m&d).bit_count()>=5 for d in dif) for m in range(512))
```

The obstruction geometry is the same 3×3 rook chart Euler identified, but read as a code. The 18 different distance-four supports are exactly nine 2×2 rectangles and nine open crosses (the four collinear neighbors of a center, excluding it). Any two omitted coordinates lie in a rectangle or cross, so seven reads cannot correct an error; omitting just one always works. Five-site noiseless banks fail exactly when the four erased sites are one of those rectangles or crosses. The 90 five-site erased sets containing a minimum support are distinct, and the 36 residual five-site erased sets are exactly the distance-five supports. Thus four reads never suffice. The arithmetic list above also verifies these geometric descriptions: in lexicographic order of P after {0,1}, the rook coordinates are (1,2),(1,3),(1,4),(0,2),(0,3),(0,4),(5,4),(5,3),(5,2), with 5 the hidden label.

## Links outward

- [Petersen cyclic-four seam and marked tower](shannon-octahedral-slab-dual-symmetry-tower-cyclic-four.md): this is the larger ten-site counterpart of an integral overlap which cannot be replaced by a group name.
- [Gilbreath sparse named guard](gilbreath_250_mod46_named_wheel_guard.md): checking wrong bits is a different problem from checking a merely aggregate row, much as the 18 minimum support patterns restrict admissible gauge readouts.
- [Confluent Hasse observer audit](../05-knowledge/results/confluent_consecutive_hasse_observer_thm4010_independent_audit.out): the old jet Smith lists have nontrivial integral scales even where rational rank is full. Here two orthogonal frames recover the signed register exactly and a separate Hamming theorem prices literal reads; no assertion equating their costs.
- [Prime telescope to 21](../05-knowledge/results/prime_telescope_21.out): the exact denominator 1658880 of the product over the first eight primes equals Euler's final group order; this is a numerical echo, not a group proof.
