# Exact window transfer and black lines hidden in every proper window

This studies the fixed-Hamilton-path frames underlying the [merged metagraph](../metagraph_parity_views_20261203/README.md), not a different single-arc flip graph. Fix positions 0,…,n−1 along the path; its consecutive comparisons are forward. Let m(n)=binom(n−1,2) and Ω_n be the binary choices of all free chords (pairs of distance≥2). Write F for complementing those bits, and R for reflection of positions followed by taking converse, so on forward bits R simply reflects the position pairs. A literal line is {t,Ft}; it is blue if Rt=t, black otherwise. For a second counting convention, identify a black literal line with its reflected partner. Ordinary tournament isomorphism and merging converses affect the endpoints; they do not turn equal-looking parallel lines into one line. We explicitly distinguish reflected pairs from literal lines.

## 1. The exact transfer behind all contiguous windows

Construct a directed renewal graph D_n on Ω_n. An edge is an (n+1)-frame whose prefix and suffix length-n windows give its directed endpoints. For given t,u the endpoints can be joined iff their overlapping length-(n−1) restrictions agree, and then there are exactly two choices for the missing outermost chord. Outdegree and indegree are 2^(n−1).

Let P be the uniform transition matrix on this directed graph, counting the parallel edges. For 0≤L≤n−2, put r=n−L. The only test for P^L(t,u)>0 is agreement of the length-r overlap. Indeed the new chord bits entering each time are independent, and no bit once discarded from a sliding suffix can reappear. More concretely, a bit can be read in strips by its chord distance d. For d between 2 and n−1 its strip is an ordinary shift register of length n−d. Each step shifts every strip by one, adding one independent input per strip; the fresh distance-n chord is a blind bit of the edge label and disappears before the next state. Thus P^L is uniform on the 2^(m(n)−m(r)) suffixes consistent with the retained overlap. If P^L is written with row and column permutations sorting by the retained overlap, it consists of 2^m(r) equal averaging blocks, each a square constant matrix. In particular:
    rank(P^L)=2^m(r),
    all nonzero singular values of P^L are 1,
    every exact transition count on its support is 2^(L(L+1)/2).
The final identity multiplies by the outdegree to the Lth power. At L=n−2 all old free chords have been forgotten and P^(n−2) is the uniform rank-one projector. It stays that projector at all larger L. This is an **exact** loss of framed memory, not an asymptotic mixing estimate. On the nonconstant subspace all eigenvalues are zero and the rank sequence determines the nilpotent Jordan blocks: length exactly j has multiplicity r_(j−1)−2r_j+r_(j+1), where r_L denotes the full rank of P^L (the constant contribution cancels).

The checks respect the line symmetries. F complements the retained overlap, and commutes with P; R exchanges prefixes and suffixes, giving RPR=Pᵀ. Before the last overlap disappears, on the complement-even and complement-odd subspaces the ranks are each half of 2^m(r), since F has no fixed frame for r≥3. At r=2 the ranks are 1 and 0. These statements concern frames, **not** a Markov transition rule on isomorphism classes.

**First failure of forgetting the frame.** With the three free bits at n=4 ordered (02,03,13), masks 0 and 4 both belong to the same strong ordinary class (five paths). Their last-three-vertex frames are respectively cyclic and transitive. The first cannot slide to a transitive four-vertex class in one step; the second can, with probability 1/4 (both new state bits forward). Thus not even the merged class partition is strongly lumpable: two frames in the same block have different transition laws to another block. At n=3 the two frames already are the two classes. Keep at least a suffix readout when doing this growth operation.

## 2. Two-ended growth transports line colours exactly

For n≥3 delete the first and last positions of an (n+2)-frame. This commutes with F and R, so it projects lines. The omitted free chords number 2n−1. Reflection acts on them as one fixed outermost chord plus n−1 exchanged pairs. Consequently:
- Over a blue **literal** line downstairs there are 2^(2n−1) literal lifts, exactly 2^n blue. The remaining 2^(2n−1)−2^n black literal lifts are grouped into reflected pairs if using that convention.
- Over a black literal line downstairs all 2^(2n−1) lifts are black. In the reflected-pair convention a downstairs black pair has 2^(2n−1) lifted black pairs.

At these orders no literal line is taken to itself by R in the black case: R(t)=F(t) would require a fixed reflection chord to equal its own complement (the outermost chord suffices). To count lifts over a literal line simply fix one of its two downstairs endpoints; each upstairs line is counted once. For a random enlargement over a blue frame the probability of staying blue is exactly 2^(-(n−1)); the mismatches in the n−1 new exchanged pairs are independent bits. Once a central projection is black no enlargement can be blue. This law describes line ancestry under a specified frame trimming, not a unique parent rule on merged nodes.

## 3. Classify black lines that every proper contiguous window misses

Take 4≤w<n and require every length-w window to be blue. At chord distance d, the forward bits in a window of length w form a palindrome of length w−d. Two adjacent palindrome restrictions yield equality of bits two apart in their union, by composing their reflections. Sliding this union through the strip gives period two on the entire distance-d strip whenever w−d≥2. If w−d is even, a reflection also exchanges parity, so the strip is constant. If w−d is odd, there are exactly two free parity bits. Distances d≥w−1 are unrestricted (only a one-bit test or none). This proves the exact number
    2^[ binom(n−w+2,2) + Σ_(d=2..w−2)(1+[w−d odd]) ].
The same argument applies at w=3 with an empty sum. If two consecutive window lengths w,w+1 are both tested, with n≥w+2, all strips up to d=w−1 become constant. Longer strips remain free. For a general specified collection of windows, form at each distance a graph on the possible starting positions, linking bits those window reflections equate. Each connected component is exactly one independent bit. One may additionally pin chord bits or assign signed equality constraints; then a component is either forced, freely binary, or inconsistent according to its path parities. This is an exact construction and counting recipe for arbitrary combinations of window constraints.

Now require **every proper contiguous window** to be blue. For d≤n−3, the length-(d+2) windows force equality of every adjacent pair in its strip. The higher two distances are free: distance n−2 has two bits and distance n−1 has one. The full frame is black iff the two distance-(n−2) bits differ. This is necessary and sufficient, including n=4. Hence there are, at every n≥4,
    2^(n−2) globally black frames with no black proper window;
    2^(n−3) such literal black lines;
    2^(n−4) such pairs of reflected lines.
They are determined by n−4 short stripe bits, a disagreement side, and the longest chord. Their invisible disagreement is not a statistical effect: it is carried by the one pair that no shorter window can compare.

**Separate reports from joint recovery.** Saying that every proper window is individually blue is weaker than knowing the ordered windows themselves. The two maximal proper windows together recover every chord except the longest, which is fixed by reflection anyway. Thus their joint framed data determines the global color exactly, and has precisely two full-frame lifts differing only in the longest comparison. The unresolved bit controls whether the marked Hamiltonian path closes to a directed cycle. In a hidden-black frame, the two windows can each pass their own symmetry test but disagree across the global reflected pair. This is why pooling two blue labels loses information that aligning their entire overlap preserves.

## 4. Some wiring is forced, even after forgetting the window

For a framed line, let c3 be the cyclic triangle count and d_s,d_t be the outdegrees at the initial and terminal spine positions. Complement off the spine sends degree d_i to n−1−d_i except for +1 at the initial site and −1 at the final site. Since c3=binom(n,3)−Σ_i binom(d_i,2), the change along the line is
    c3(Ft)−c3(t)=d_s−d_t−1.
On the invisible-black family, let k be the number of forward short stripe bits plus the forward bit of the longest chord, ignoring the side of the disagreement. There are n−3 such bits. The two near-long endpoint chords contribute exactly one forward comparison in total, and the consecutive endpoint pairs are forward. Hence d_s−d_t=4−n+2k and the exact oriented triangle changes are
    2k−(n−3), with multiplicity 2·binom(n−3,k) among frames.
Complement reverses the sign. Thus at even order these edges form a bipartite subgraph by triangle-count parity and can never be loops, even after merging converse classes. At odd order they preserve parity; the number of equal-level literal lines is binom(n−3,(n−3)/2), and only these can be loops. Equality of levels does not imply a loop.

### Finite wiring census of the invisible family

Canonicalize the tournaments at the two ends, then merge with their converses, keeping one representative per reflected pair. This does not enumerate every metagraph line. It evaluates the exact all-order family above.

| Order | Reflected pairs | Occupied unordered class pairs | Incident merged nodes | Loops |
|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 2 | 0 |
| 5 | 2 | 2 | 3 | 1 |
| 6 | 4 | 4 | 6 | 0 |
| 7 | 8 | 8 | 15 | 0 |
| 8 | 16 | 16 | 28 | 0 |
| 9 | 32 | 32 | 60 | 0 |

There are no parallel **reflected pairs** in this restricted census; the literal multiplicity is two per pair. Nonmatching components do occur. At order eight their nontrivial departures from isolated edges have 3 and 5 nodes, and at order nine 3, 3 and 4 nodes. There is no all-order claim about injectivity or these component shapes.

The division of responsibilities is now exact in these cases: the window compatibility graph governs frame renewal; the reflection defect governs colour and what local windows can see; class canonicalization controls the surviving extra coincidences. Counting alone cannot substitute for the last step, as the first lumpability counterexample shows.

[Replay](replay.js): exact small transfers, the first class-level failure, hidden-frame classification, triangle increments, and canonical wiring.
