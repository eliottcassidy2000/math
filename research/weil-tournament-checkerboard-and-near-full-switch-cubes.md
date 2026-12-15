# Two-arc checkerboards and almost-full cubes of tournament classes

The nine-clock partner-return prompt motivates an interaction read: what survives after all one-bit marginals have been subtracted? The following is a tournament construction, not an identification of the matching walk with a tournament walk.

## 1. Two switches have three exact retention fractions

Fix four labeled vertices and two free arcs. On the four settings (00,10,01,11) give a signed contrast coefficients (1,−1,−1,1). Its four point masses have both one-bit marginals zero. The TV retention fraction under any read is the sum of the absolute aggregated coefficients divided by four.

There are 240 two-dimensional arc faces. The complete result, for either the unmarked isomorphism class or the scalar number H of directed Hamiltonian paths, is:

| Free arcs | Frames | Fraction retained |
|---|---:|---:|
| Share an endpoint | 192 | 1/2 |
| Disjoint, an even number of arrows from first pair to second | 24 | 0 |
| Disjoint, an odd number of arrows from first pair to second | 24 | 1 |

Only the last row visits all four classes. On those faces the two converse classes (scores 0222 and 1113) lie at opposite corners, and H merges them. Yet that merger loses none of the checkerboard TV: both corners have the same sign. The other scores 0123 and 1122 give H=1 and 5, while the converse pair both give 3. Thus recovering the interaction need not recover the class.

The elementary replay below establishes the census by evaluating 2^6 boards, then the four corners of each face. For using sorted score as a class label: a score 3 or 0 allows deletion of a dominating or dominated vertex and leaves the unique 3-tournament of specified kind (transitive or cyclic). The only remaining score is 1122. In it fix any directed triangle. The fourth vertex must beat one or two triangle vertices; cyclic rotations identify all placements of either kind. The two kinds give the same class: for triangle 0→1→2→0 and fourth vertex 3 beating only 0, the triangle 3→0→1→3 has fourth vertex 2 beating both 3 and 0. This also proves the identification independently of the census.

A fair auxiliary bit X encodes a named partner bit B on this square via (X,X⊕B). Both marginals are fair and the TV difference between two laws of B is exactly their bias difference. Hence the supplied unclocked partner gap 1/12 can be read with exactly 1/12, 1/24, or zero visible gap, depending on the frame. The signs from the excursion-length report are retained up to a fixed sign convention whenever the projection does not annihilate the contrast. In the half case this concerns the optimal distinguisher using the full read, not the recoverability of each outcome's partner bit.

### Ordered copies and the Chan–Pak observable

Orient every edge between blocks forward in block order. The strongly connected components are intrinsically ordered, and cutting their ordered list at cumulative sizes 4,8,… recovers each block even if a block itself has several components. A chain of k good squares has 4^k distinct unmarked classes with 2k free edges. Every Hamiltonian path must traverse the blocks in order, so H multiplies. Exactly the (k+1)(k+2)/2 values 3^a 5^b with a,b≥0 and a+b≤k occur. Initially choose each frame's origin so its partner bit is 1 exactly when the local H is 3. Then the 3-adic valuation of total H is the number of marked partner bits, not just their parity, while H forgets their positions. At 100 vertices, 25 blocks give 4^25 classes but just 351 possible H-values. This restricted family misses 19 and 163, as well as the two neighbors 99 and 101 of 100. That is an exact obstruction for this product construction, not a Chan–Pak obstruction on arbitrary tournaments. Compare the [archived Berggren-to-Chan–Pak lift and its distinct scalar collision](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/session256_chan_pak_triples_20261111/SYNTHESIS.md).

The arithmetic route to 19 and 163 is separate: the [archived CM note](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md) reaches them by 4p−1 for p=5,41. Ramanujan's [1914 approximation paper, eq. (4)](https://ramanujan.sirinudi.org/Volumes/published/ram06.html) literally has exponents −1/12 on k and +1/24 on q in an odd-factor product. Here 1/12 comes from the given partner bias and 1/24 from a finite TV contraction; no j-invariant, zeta regularization, or approximation to π follows from that equality of numbers.

## 2. Keep almost every arc free without any isomorphism collision

For m≥2 let d=ceil(log₂ m). There is one face on n=m+d+6 vertices with all binom(m,2) core arcs free, whose 2^binom(m,2) completions are pairwise nonisomorphic. The six extra vertices let the tournament recover its own coordinate system. In the spirit of the [archived toothpick port recovery](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/tournament_joint_parity_20261102/toothpick.md), a port is recovered by incidence before we use it as an address. There is no toothpick population identity here.

* Make three sensor pairs, internally an arc each, and orient between pairs forward in pair order. A bit on a sensor means the tested vertex beats both members. Every middle vertex has sensor word 100; every core vertex has word 110.
* Make a transitive chain of d middle vertices. Give the m core vertices distinct words in {0,1}^d specifying their arrows toward that chain. Include one word alternating 0 and 1 along the chain. The only free arcs lie inside the core.

Call two vertices twins if their arrows to every third vertex agree. The three sensor pairs are exactly the twin pairs. Two different sensor columns differ on middle or core vertices, so across pairs there are no twins. A nonsensor can have the same arrows as a vertex in sensor pair i to the other pairs only if its sensor word agrees, outside i, with the sensor's pattern of losses to earlier pairs and wins over later pairs. Completing the i-th coordinate arbitrarily always makes a nondecreasing word. Both nonsensor words have a descent, excluding twins with sensors. Core vertices have distinct words on the middle chain. Middle and core differ on their sensor words. Nonconsecutive middle vertices are distinguished by an intervening middle vertex, and consecutive ones by the core vertex with the alternating word. This accounts for every possible pair. For d=1 the middle–middle conditions are vacuous.

An isomorphism now recovers the sensors, their order, the middle chain in order, and each core vertex by its word. Hence it recovers every free arc. If needed, an additional universal source pads the construction to the next size: a tournament with an adjoined universal source can be decoded by deleting its unique source.

In fact if f(n) is the minimum number of fixed arcs in any face all of whose completions are pairwise nonisomorphic, then

    f(n)=n log₂ n+O(n).

The construction gives the upper bound: choose maximal m with m+ceil(log₂m)+6≤n, so padding is at most one. For the lower bound put N=binom(n,2). Burnside gives a_n=(2^N/n!)(1+o(1)) unmarked classes by the following direct estimate. A permutation with an even cycle fixes no tournament (the half-turn on a pair of opposite points reverses their arc). For a permutation with all cycles odd and s moved vertices, any unordered pair having at least one moved endpoint lies in an orbit of length at least three: no swapped pair is possible and all orbit lengths are odd. These pairs number s(n−s)+binom(s,2)≥s(n−1)/2. Therefore the fraction of tournaments fixed by this permutation is at most 2^(−s(n−1)/3). There are at most n^s permutations for each s. Summing the geometric upper bound gives o(1) for all nonidentity contributions (it even suffices to start at s=1). Since a face with f fixed arcs has 2^(N−f) completions, f≥log₂(n!)−o(1). This matches the n log₂ n leading term. For instance m=100 uses seven middle vertices and six sensors, leaving 4950 arcs free on 113 vertices. Nothing here assumes a typical completion or excludes symmetries by a random-case estimate.

## Finite replay for the 240 two-arc faces

```python
from collections import Counter
from itertools import combinations, permutations

E = list(combinations(range(4), 2))
reads = []
for k in range(64):
    arcs = {(b,a) if k>>i&1 else (a,b) for i,(a,b) in enumerate(E)}
    score = tuple(sorted(sum((v,u) in arcs for u in range(4)) for v in range(4)))
    H = sum(all(e in arcs for e in zip(P,P[1:])) for P in permutations(range(4)))
    reads.append((score,H))

def retention_units(values):
    c = Counter()
    for v,s in zip(values,(1,-1,-1,1)):
        c[v] += s
    return sum(map(abs,c.values()))

out = Counter()
for i,j in combinations(range(6),2):
    incident = bool(set(E[i]) & set(E[j]))
    mask = (1<<i)|(1<<j)
    for k in range(64):
        if k&mask: continue
        C,H = zip(*(reads[k^x] for x in (0,1<<i,1<<j,mask)))
        odd = False
        if not incident:
            A,B = map(set,(E[i],E[j]))
            odd = sum((b if k>>h&1 else a) in A
                      for h,(a,b) in enumerate(E)
                      if (a in A and b in B) or (a in B and b in A)) % 2
        out[incident,odd,retention_units(C),retention_units(H),len(set(C))] += 1
assert Counter((i,r,h) for (i,o,r,h,u),v in out.items() for _ in range(v)) == {
    (True,2,2):192,(False,0,0):24,(False,4,4):24}
assert all((not i and o) == (u==4) for i,o,r,h,u in out)
assert dict(reads) == {(0,1,2,3):1,(0,2,2,2):3,(1,1,1,3):3,(1,1,2,2):5}
```
