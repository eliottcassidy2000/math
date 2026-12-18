# Pentagons classify the non-three-periodic Ferrers majority banks

Follow-up to the [tripartite directed-four-cycle test](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md)
and [cross-Ferrers census](https://github.com/eliottcassidy2000/math/blob/8cc6ff3d1ff4cd72d92eb882dbb338057784bc6a/research/cauchy-pollock-cross-ferrers-majority-bank-exact-census.md).
Scope: orientations of complete tripartite graphs. Their nonnegative
integer circulations give the **magnitude-by-magnitude balanced** trades
of the majority bank, permitting repeated label slots. This does not
classify longer modular first-and-third moment identities without such
pairings, nor positive-index Pollock representations.

## The sharp 3 → 5 criterion

Suppose there is no directed cycle of length four. Then:
* If there is no directed pentagon, every nontrivial strongly connected
  component consists of three nonempty pieces directed uniformly in
  a three-cycle, one piece from each original part. Therefore every
  directed cycle has length divisible by three.
* If there is a directed pentagon, there is also a directed triangle. The
  positive circulation lengths are exactly {3,5,6} union {8,9,...}, plus
  length 7 iff the graph has a directed 7-cycle.
* With no pentagon the circulation lengths are all positive multiples
  of 3 if there is a triangle, and none if the graph is acyclic.

Proof: a shortest directed cycle is chordless. A chordless cycle in a
complete tripartite graph has length at most four (at length 5 or more,
absence of chords at distances two and three would force every vertex
to have the same color as two adjacent vertices). Thus any cycle in
the four-cycle-free setting yields a triangle.

Assume there are no directed 4 or 5 cycles, and let m be the length of a
shortest directed cycle whose length is not divisible by 3. If m=1 mod 3,
then m>=7. A chord at forward distance three closes a 4-cycle if pointing
backward, or shortens to m-2=2 mod 3 if pointing forward. So all
distance-three pairs are same-part. Since gcd(m,3)=1, the entire cycle
is in one part, impossible.

If m=2 mod 3, then m>=8. At distance four a backward chord closes a
5-cycle, and a forward chord shortens to m-3=2 mod 3. Thus all distance-
four pairs are same-part, and the color word has period dividing gcd(m,4).
If it uses at most two colors, its bipartite directed cycle would force
a directed square (apply the same shortest-cycle chord argument for two
parts). Otherwise m is divisible by 4 and its proper four-letter repeating
pattern is, up to shifts and colors, A B A C. Each B/C pair at forward
distance two must point backward; pointing forward creates a shorter
cycle of length m-1=1 mod 3. The resulting B/C vertices form a directed
bipartite cycle, again impossible.

In a strongly connected nontrivial component all closed walks are sums
of directed cycles, so all their lengths are divisible by 3. Path lengths
from a root modulo 3 partition it into three nonempty phases (append the
same return path to compare two lengths). Edges advance one phase, hence
two vertices in the same phase lie in the same original part. A strongly
connected component with cycles uses all three parts since a bipartite
one would force a directed square. Thus phases correspond to the three
parts, and all edges between successive phases have the asserted uniform
direction. Conversely such components contain only cycles of length
divisible by 3. When there is a pentagon, nonnegative sums of 3 and 5
give {3,5,6} union every integer >=8. To make length 7 otherwise, a
7-cycle is needed, because no sum of shorter allowable lengths gives 7.

This gives actual 3- and 5-slot CRT witnesses whenever the corresponding
cycle is present: attach to an arrow a label with its positive signed
magnitude at the tail, the negative of its head magnitude, and zeros
otherwise. Each cycle balances at every magnitude, so the first and all
odd moments vanish locally. The exclusion at five applies to the
magnitude-balanced subclass only.

Examples for presence/absence of 7. Give vertices colors (0,0,0,1,1,2,2).
Use outgoing adjacency bitmasks
(80,88,120,97,96,3,0) or (16,80,88,99,96,7,1).
The former has exactly cycle lengths 3,5 and the latter 3,5,6,7.
The first contains a pentagon on only five vertices (colors 2,2,1);
the second shows length 7 can already occur with parts (3,2,2).
The other minimally possible color multiplicities (3,3,1) also occur,
with colors (0,0,0,1,1,1,2) and masks (32,48,56,67,65,64,7).

## Closed labelled count for boards safe at both four and five

Let F(x,y,z) count orientations with neither a directed square nor a
directed pentagon, using exponential variables for the three separately
labelled parts. Then
```
F = 1 / (exp(-x)+exp(-y)+exp(-z)-2 - 2(exp(x)-1)(exp(y)-1)(exp(z)-1)).
```
The strong components form a chain of cyclic components and singleton
runs. A maximal monochromatic singleton run is an unordered set. To
justify uniqueness, any two components have edges between them unless
both are singletons of the same part; the DAG orders every comparable
pair, and the only choices in a linear extension are adjacent swaps of
such same-part singletons. Adjacent incomparable singleton swaps do not
change the run decomposition. Conversely arbitrary sequences of cyclic
blocks interleaved with such runs give orientations with the required
unique strong components: all available inter-block edges point forward.
A cyclic block has generating function B=2XYZ, where (X,Y,Z) are the
exponential series for nonempty sets of each color. The run-only series R
consists of Smirnov words over three colors with letter weights (X,Y,Z).
If R_i is the series ending in i, R_i=X_i(R-R_i), giving
R=1/(1-sum_i X_i/(1+X_i)). The full chain has series R/(1-BR).

Examples: on (1,1,1) the count is 8; on (2,2,2) it is 1012. Direct
enumeration there found 426 acyclic, 586 cyclic with neither a square
nor pentagon, 168 square-free with a pentagon, and 2916 with a square.
This sharpens the 1180 four-slot census at the paired five-slot boundary.

```python
from collections import Counter
def lengths(A):
    out=set()
    for i in range(len(A)):
        def f(j,mask,length):
            if A[j]>>i&1: out.add(length)
            for k in range(i+1,len(A)):
                if A[j]>>k&1 and not mask>>k&1:
                    f(k,mask|(1<<k),length+1)
        f(i,1<<i,1)
    return out
assert lengths([80,88,120,97,96,3,0])=={3,5}
assert lengths([16,80,88,99,96,7,1])=={3,5,6,7}
assert 4 not in lengths([32,48,56,67,65,64,7]) and 7 in lengths([32,48,56,67,65,64,7])
c=[0,0,1,1,2,2]
E=[(i,j) for i in range(6) for j in range(i+1,6) if c[i]!=c[j]]
C=Counter()
for m in range(1<<len(E)):
    A=[0]*6
    for t,(i,j) in enumerate(E):
        if m>>t&1: A[j]|=1<<i
        else: A[i]|=1<<j
    L=lengths(A)
    C[4 if 4 in L else 5 if 5 in L else 3 if 3 in L else 0]+=1
assert C=={0:426,3:586,4:2916,5:168}
```

## Cyclic-component distribution

Put a marker u on each cyclic SCC by replacing 2XYZ by 2uXYZ in
F. For part sizes (2,2,2) the counts with 0,1,2 cyclic components are
426, 554, 32. For (3,2,2) they are 2,286, 3,558, 384, and for
(3,3,3) they are 122,190, 278,750, 91,584, 1,728. Labels are named and
axis signs are normalized. The 32 with two cyclic components at (2,2,2)
can also be counted directly by ordering two triples: 2^3 choices for
which vertex of each color comes first, and 2^2 choices of orientations.

Independent concurrent results: [cyclic-block structure](https://github.com/eliottcassidy2000/abstract-structures/blob/a7b1d8e5ba57e4138335d7d74d466c8ef3c25515/abstract-concepts/pollock-tripartite-four-five-cycle-majority-structure.md), [four-spectra and sparse realization](https://github.com/eliottcassidy2000/math/blob/4793284ff066dd74f906974a8aea00f18d01b1cf/research/heraclitus-pollock-balanced-arity-five-cycle-threshold.md), and [marked sentinel count](https://github.com/eliottcassidy2000/abstract-structures/blob/6b97aaf349b9f745fa129f66b35a717933484ddc/concepts/coherence-vs-cost/pollock-marked-sentinel-five-slot-ferrers-law.md).
