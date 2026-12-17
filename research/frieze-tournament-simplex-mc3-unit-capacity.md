# Frieze-compatible tournament simplices and the first MC3 collision

This combines [the tournament/simplex identity](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/01-canon/theorems/THM-152-simplicial-identity.md) with [the archived eighth-wedge/frieze/MC3 gcd dictionary](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). “MC3” here means the cycle-semiring comparison of [Bridoux–Crespelle–Phan–Richard](https://arxiv.org/abs/2504.11943), not rank-three Max-Cut. We use the Ptolemy identities of [Conway–Coxeter friezes](https://www.numdam.org/item/10.5802/alco.180.pdf), but do not impose a polygonal unit boundary.

## The tetrahedron test

Given a labelled tournament on n ≥ 2 vertices, call its arc directions the signs of a skew array. It is possible to choose nonzero real edge labels with these signs that satisfy all rank-two Plücker relations if and only if the tournament is switching-equivalent to a total order. This real classification is known ([A Theory of Tournament Representations](https://arxiv.org/abs/2110.05188)); the following pivot proof also supplies the integer and modular chart used below.

Switch the vertex signs to make a chosen pivot 0 point to all others. If D consists of pairwise determinants, then D(0,i)>0 and the pivot-Plücker equations give

    D(i,j)/(D(0,i)D(0,j)) = x_j − x_i

for suitably chosen real x_i (e.g. x_i=D(r,i)/(D(0,r)D(0,i)) for one r≠0). The complement of the pivot must therefore be transitive. Conversely, in the normalized order take v_0=(1,0), v_i=(−(i−1),1) for i=1,…,n−1, and let D(i,j)=det(v_i,v_j). Now D(0,i)=1 and D(i,j)=j−i for i,j≠0. Undo the switch by multiplying the corresponding v_i by −1.

Equivalently there is an obstruction exactly when some tetrahedron has all three signed terms of its four-vertex Pfaffian pointing the same way: the ±1 skew adjacency has |Pf|=3 there. This is invariant under relabelling and switching. On a tetrahedron containing the normalized pivot the obstruction is exactly a directed triangle among its other vertices. Thus checking the anchored tetrahedra suffices. When the test passes, the normalized tournament's transitive-face complex is the full simplex. This is not a claim that switching preserves the original tournament's transitive faces.

## Add the arithmetic condition: every edge must be a unit

Fix N≥2, and write p for its smallest prime factor, allowing p=N when N is prime. Require the labels to be integral, have the original real signs, satisfy Ptolemy exactly over the integers, and reduce to units on every edge mod N. Such a lift exists exactly when the real tetrahedron test passes and **n≤p+1**.

For necessity, reduce mod p. With a unit pivot, normalize the n−1 other vertices to slopes over F_p. Their edge labels, after dividing out the two pivot labels, are slope differences by the same Plücker equation; in particular all slope residues are distinct. This uses only the pivot and the equations with that pivot, so applies even if no factorization into columns was supplied. For sufficiency the consecutive-slope construction above has every nonpivot distance between 1 and n−2 < p, and hence every edge is a unit. It also optimizes the largest absolute edge label among integral lifts with all pivot magnitudes one: the normalized slopes are distinct integers up to a common additive constant, so their span is at least n−2. The n=2 bank still needs the pivot label of magnitude one.

For a fixed chart with normalization D(0,i)=1 and one chosen slope pinned to zero mod N, the exact number of unit-edge modular fills is

    ∏_(q^a || N) q^((a−1)(n−2)) · (q−1)(q−2)…(q−(n−2)),

with a factor zero if n−2≥q. This is just distinct named slopes mod q, independent lifts mod q^a, then CRT. For n=2 the product is 1. Every such modular fill admits exact integer lifts with the required normalized real order: choose successive representatives in increasing order by adding whole multiples of N and subtract a common multiple of N to pin the marked slope to zero. This counts modular fills, not all integral lifts and not unit-boundary polygonal friezes.

## MC3 sees the first overflow

On an edge labelled by a nonzero integer difference d, the return x↦x+d mod N has gcd(|d|,N) cycles. This is the first return of the product of an |d|-cycle and an N-cycle at a fixed address of the first factor. A unit seam is exactly a one-cycle return. On the consecutive bank with p+2 vertices the nonpivot slopes are 0,…,p and there is exactly one seam with more than one cycle: the two extremes, distance p. More generally if all the slopes are distinct modulo N, every nonunit seam exhibits a proper gcd; that promise matters (a zero difference mod N need not factor N). Example: N=35 admits at most six vertices, and the canonical seven-vertex lift has precisely one split seam, with five return cycles of length seven.

For a composite binary N, the maximum n is exactly one more than its smallest prime factor. An oracle taking n in binary for this **succinct** capacity threshold would therefore give factoring by binary search and division. This does not give such an oracle. Writing out the simplex edge data costs Ω(n²) and is a different input model.

## What this gives the Mondrian investigation

The fan equations do force every *label* once the anchored labels and slopes are supplied. They do not select those labels from an unmarked menu or realize them as widths, heights, and equal-area nonoverlapping rectangles. The tetrahedron test is a cheap rejection test for a proposed determinant seam encoding; the arithmetic threshold is a separate rejection test. Neither is a reduction to the Mondrian decision problem or a resolution of P vs NP. In a reduction the next obligation is to define an actual geometric seam whose allowed values are those slopes, with the intended marks recoverable in every valid tiling.

Replay: enumerated all 33,866 labelled tournaments at orders 2–6, obtaining 2, 8, 48, 384 and 3,840 passing tournaments respectively (the general count is 2^(n−1)(n−1)!, by fixing a pivot, its switch, and the residual order). Scanned every modulus from 4 through 255 for the one-defect consecutive bank.
