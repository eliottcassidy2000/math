# Two-arc tournament selectors form cubes, with a hidden Heegner mode

A four-vertex tournament has four isomorphism types: transitive T, a source over a cyclic triple O, a sink below a cyclic triple I, and strongly connected S, with respective outdegree lists 0123, 1113, 0222, and 1122. Hold four arcs fixed and choose two arc orientations freely.

**Classification.** The face contains all four types iff the free arcs are disjoint and the 2-by-2 matrix of orientations across the resulting two shores has odd weight. In total there are 24 labelled selector faces: eight for each of the three perfect matchings. Here and below “labelled” keeps the four vertices distinct.

* For adjacent free arcs, both touch a vertex x. If the fixed complementary triple is cyclic, then O and I require all three x-arcs respectively out and in. If that triple is a→b→c with a→c, the two types instead require x to lose to a,c and beat b for O, or the reverse for I: in the O case a is the source, b→c→x→b is the cycle, and in the I case c is the sink and a→b→x→a is the cycle. Either way, the required x-words are complementary and at least one x-arc is frozen.
* With disjoint free arcs, take the two pairs as shores. If the cross matrix has odd weight, swaps within shores and global converse reduce its sole minority edge to a chosen corner. Checking the four free arc settings yields T,I,O,S (representative: normally orient increasing labels 0,1,2,3, reverse cross edge 12, and freely flip 01 and 23). If the cross matrix has even weight, each shore's two vertices have opposite outdegree parity regardless of the flips: the sum of their total outdegrees is one plus the number of arcs directed out across the shore. O and I require all four outdegrees to have the same parity, so neither occurs in that face.

## The exact family behind the two-arc choice

At O or I all three matching faces are selectors. At T or S exactly one is: pair the two odd outdegrees and the two even outdegrees. In each selector the two hubs O,I are opposite corners, since flipping one free arc toggles exactly two outdegree parities. The graph of single-arc moves belonging to a selector has two **32-vertex** components, each obtained by doubling every edge of a cube and subdividing both copies once. One intermediate vertex is T, and the other S. To see this, suppress the intermediates and identify the two parallel edges. Each hub move reverses both arcs of one of the three perfect matchings. The matching masks are three independent vectors in the six-dimensional arc space (their supports partition the edges of K4). They preserve the all-equal degree-parity condition; the 16 hubs therefore form two orbits of size eight, actual 3-cubes. The four isomorphism types forget both the cube address and the choice of cube.

A depth-n analogue of the archived [toothpick tournament grammar](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/toothpick_grammar_creators_20261116/TOOTHPICK.md) grows by appending an independent selector block (all earlier blocks beat all later ones). This builds a rooted 4-ary family, with 4^n distinct unlabelled tournaments on 4n vertices; entire strong components are confined to a block, and their canonical order can be split at the known multiples of four to recover the word of local classes. This is an induced-extension subfamily, not the full A139250 toothpick process or A000568 extension graph.

The Hamilton-path counts on T,O,I,S are 1,3,3,5 by direct four-point enumeration. A spanning directed path in the ordered sum is a concatenation, so the value readout is 3^a 5^b. This supplies a sharp Chan–Pak negative control: even if one permits an arbitrary common payload factor h, no two positive counts in this family have ratio seven, by the 7-valuation. In contrast 125−25=100 on three blocks (the 25 uses a neutral third block), and 225−125=100 on four blocks after padding. Thus the ±100 test is not a sevenfold detector.

## Return-direction bits versus endpoint bits

On either hub cube, follow a nonbacktracking walk (choose either of the two axes other than the last one, equally). The remembered direction is exactly the partner channel K=(J−I)/2 on three choices: its genuine contrast is −1/2. A named first-axis hit after k transitions has signed excess (2/3)(−1/2)^k over 1/3. If k itself is independently geometric on {1,2,...} with success probability p, its unrecorded signed excess is −2p/[3(3−p)]. At p=1/3 that is exactly −1/12. This derives the matching number for this stopping law only; it is not ζ(−1) and requires no divergent summation.

The endpoint does not recover that bit. Fix the first axis 0 and count ℓ steps including that step. With the starting vertex as origin, keep N_ℓ(x,a), the count of words ending at x with final axis a. The exact recursion is
```
N_1(e_0,0)=1;
N_(ℓ+1)(x,b)=sum_(a != b) N_ℓ(x XOR e_b,a).
```
At ℓ=4 the aliased endpoint with odd uses of axes 1 and 2 is reached by 0120, 0210, 0102 and 0201. The first two end at axis 0, the others do not. The whole endpoint can correctly classify the first-axis hit through ℓ=3, but cannot from ℓ=4 on. The minimal number of errors over the 2^(ℓ−1) words is 0,0,0,2,4,10,22 for ℓ=1,...,7. At ℓ=8 all twelve parity-legal cells lie between 7 and 14, and each subsequent legal cell is a sum of two predecessor cells. Thus the bound “maximum ≤ twice minimum” persists. At every endpoint the counts for two nonzero axes then sum to at least the count for axis 0, so even the optimal endpoint decoder never beats predicting “no hit” without looking. For every ℓ≥6 (checking ℓ=6,7 separately), its optimal error probability is exactly the unconditional hit probability (1+2(−1/2)^(ℓ−1))/3. This is about this finite cube model, independent of whether a named-partner read is available on a nine-clock trajectory.

## A genuine −7 mode, and why 19 and 163 behave differently

Fourier twist the cube by the character (−1)^(x_0), i.e. put a minus on each arrival via axis 0. Before dividing by the branching factor 2, the signed next-axis matrix, on the reflection-symmetric subspace where coordinates 1 and 2 agree, is
```
[ 0  2 ]
[-1  1 ]
```
with polynomial X²−X+2. Its roots (1±sqrt(−7))/2 are exactly the Heegner coordinates from the [archived Paley/Collatz and Ramanujan π note](https://github.com/eliottcassidy2000/math/blob/af9644e07a980408b07f17424d4e72b55ebaa7ed/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md). Thus the −7 bridge is an exact spectral field equality. It is not the same mode as the ordinary partner contrast, which is real and rational.

For any positive integer weights a between axis 0 and the other axes in both directions, and b between the two ordinary axes, the signed block has polynomial X²−bX+2a². Whenever it is irreducible with negative discriminant, 2 cannot be inert in its root field: the norm 2a² has odd 2-valuation, whereas in an inert quadratic field every nonzero algebraic integer norm has even 2-valuation by unique prime-ideal factorization. Both discriminants −19 and −163 are 5 mod 8, so 2 is inert in both. Neither can occur with this reciprocal weighting.

Dropping reciprocity gives an explicit sharp escape: put weight 1 on transitions from axis 0 to each other axis, weight (d+1)/2 on transitions back to 0, and weight 2 between the other two. The twisted block has trace 2 and determinant d+1, yielding roots 1±sqrt(−d) for d=19 or 163. As integer multigraph walks these are exact. To make a stochastic model while keeping the field, divide all weights by one common maximum row sum and send unused probability to a cemetery state with zero Fourier readout; nonuniform row-by-row normalization need not preserve the field. This produces a concrete reciprocity obstruction and a controlled way around it, not a claim that the weighted tournament computes a new approximation to π.
