# The Petersen report bank needs four summary bits, five votes, or thirteen bits for the whole state

Follow-up to the [Gilbreath endpoint odd-cut criterion](https://github.com/eliottcassidy2000/math/blob/f57f366cda30544f4ff2f8ba43ffd02b95dffe1a/research/selberg-gilbreath-noisy-marked-endpoint-odd-cut.md)
and the [Petersen/K6 matching dictionary](https://github.com/eliottcassidy2000/math/blob/1221fe08427cd5b73c39e2a60f77139a29c29606/research/riemann-petersen-subset-sum-doily-and-pollock-reflection.md).
Each physical edge reports the XOR of its endpoint labels. At most one
report is wrong. First target the XOR over all ten vertices; then target
the full relative state of nine bits. A register means a fixed XOR of
the physical reports, and a decoder may be nonlinear.

## Three-register criterion

For an even marked set T, quotient any linear summary by the subspace
of noiseless outputs with target value zero. Translating by such an
output cannot change which target values are consistent with the fault
budget, so the quotient loses no value for this query. It leaves one
target output A (an edge subset with odd boundary T), and syndrome
outputs (each of even boundary). With at most two syndrome bits, an
edge error has a signature s in F2^2. It must flip A by a single
function g(s), with g(0)=0; otherwise two possible reports of opposite
target values collide. Fill unused signatures arbitrarily. If g
is linear, adding it to A makes the target row vanish on every
physical edge, impossible. If g is nonlinear, adding a linear form
makes it equal to the indicator of s nonzero. The three nonzero
signature classes then have equal boundaries, since the two syndrome
boundaries vanish. Their sum is T, so all three are disjoint T-joins.
Conversely three such joins give a majority decoder. Therefore three
or fewer linear summary bits suffice exactly when three disjoint
T-joins exist.

## Four summaries versus five strict votes

The edges of Petersen in the certificate order are
[[0,7],[0,8],[0,9],[1,5],[1,6],[1,9],[2,4],[2,6],[2,8],[3,4],[3,5],[3,7],[4,9],[5,8],[6,7]].
Its six perfect matchings are [[0,4,8,10,12],[1,3,7,11,12],[0,5,7,9,13],[2,4,6,11,13],[2,3,8,9,14],[1,5,6,10,14]]; they pairwise
intersect, and each edge belongs to two. With T all vertices and degree
three, three disjoint T-joins would be three disjoint perfect matchings,
impossible. Four linear bits suffice: use syndrome masks
[26485,31262,31656] and target mask 1111, with edge i at bit i.
The signatures of a one-edge corruption (syndrome weights 1,2,4) are
[1,2,3,6,3,5,1,4,5,7,1,6,6,7,7]. Correct the target bit exactly when the
syndrome is 1, 2, or 3. Every syndrome is zero on a noiseless word,
and the signatures 1,2,3 mark exactly the edges in the target mask.
Thus correction works on every vertex assignment.

In strict majority voting, each register must individually give T
noiselessly. Three or four votes can tolerate only one corrupted
vote, so their joins would have to be disjoint. One or two votes
tolerate none and cannot work. Five suffice by taking any five of the
six perfect matching votes. A physical error affects at most two.

This four-register budget also occurs for an actual 16-address Pascal
support in the abstract comparison model: assign ten addresses to
Petersen and split the six others into three pairs. Give each pair
three independent paths (with unmarked auxiliaries if only simple
edges are allowed). Assign each path's edges signature 1, 2, or 3,
and put all path edges in the target mask. The same four-register
decoder works. Restricting changes and errors to the Petersen board
gives the lower bound. No distribution of actual prime parities or
Gilbreath leading-wall bound is assumed.

## Full relative state: thirteen and no fewer

Use the six perfect matchings to assign each edge the pair of matchings
containing it. This is a bijection to the 15 pairs of six labels.
The even-weight subspace of F2^6 modulo the all-ones line has
dimension four. Pair vectors give its 15 distinct nonzero
elements (differences of pairs have weight at most four).
At each vertex the three incident pairs cover all six matching
names once, so the corresponding signatures sum to zero. Four
linear syndrome registers therefore vanish on every noiseless
word and distinguish all 15 physical single-edge errors and the
no-error case. Nine additional registers consisting of any spanning
tree's edge bits then recover the relative state after correction.
This is the Hamming syndrome realized directly by the Petersen/K6
duad labelling, not just a count of 15 edges.

For the lower bound, any noiselessly valid summary has a nine-
dimensional image on the cut code, since the full relative state
has nine independent bits. Choose output coordinates where these
are nine state bits and the other k outputs are syndromes. If two
physical errors have the same syndrome, their state-bit error
vectors must be identical (otherwise translating the noiseless
input gives indistinguishable opposite answers). Syndrome zero
must have correction vector zero. The correction vectors of
the 15 single-edge errors span the nine-dimensional state-bit
space: those error inputs form the standard basis of the raw
report space, and the projection onto the state registers has
rank nine. Thus 2^k-1 >=9, and k>=4. This lower bound allows any
nonlinear decoder but assumes linear summary registers.

## Replay

```python
from itertools import combinations
E=[[0,7],[0,8],[0,9],[1,5],[1,6],[1,9],[2,4],[2,6],[2,8],[3,4],[3,5],[3,7],[4,9],[5,8],[6,7]]
pm=[I for I in combinations(range(15),5) if len({v for i in I for v in E[i]})==10]
assert len(pm)==6 and all(set(I)&set(J) for I,J in combinations(pm,2))
assert all(sum(i in I for I in pm)==2 for i in range(15))
assert len({tuple(k for k,I in enumerate(pm) if i in I) for i in range(15)})==15
B=[26485,31262,31656]
A=1111
for z in range(1<<10):
    y=sum((((z>>i)^(z>>j))&1)<<k for k,(i,j) in enumerate(E))
    for e in (-1,*range(15)):
        w=y^(1<<e) if e>=0 else y
        s=sum(((w&b).bit_count()%2)<<k for k,b in enumerate(B))
        assert ((w&A).bit_count()%2 ^ (1<=s<=3)) == z.bit_count()%2
```
