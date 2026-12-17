# Four-local clock: exact Fano kernel and arbitrary optimal fan-in

Extend [Euler's four-local distance-five bank](https://github.com/eliottcassidy2000/math/blob/6a372b1dc99570fdd1227ba29632a31c061c6ec4/research/systematic-four-local-cyclic-bank-distance-five.md). For m≥8, retain the flags and append their cyclic convolution by g=1+X+X²+X⁴, over F₂. The following removes the small-clock distance replay, identifies all minimum words for m≥13, and gives a general optimal 2m-read construction.

## Exact kernel at every length

Write q=1+X+X³. Then gq=1+X⁷. If gF=0 in F₂[X]/(X^m−1), the entries of F are invariant under translation by 7, hence have period dividing gcd(7,m).

If 7 does not divide m, the kernel consists of the two constant words: all ones is killed because the fan-in is even. If 7 divides m, membership can be tested on a single period of length seven. This kernel is the cyclic ideal (q) because gq=X⁷−1 in characteristic two. The seven translates of supp(q)={0,1,3} form the Fano lines: the six nonzero differences occur once each. Each line belongs to the kernel, and so does all ones. The seven line words, their seven complements, zero and all ones give all sixteen words, since deg(g)=4 and multiplication by g has kernel dimension four at length seven. Thus the exact enumerator is
```
1+z^m                                      (7 ∤ m),
1+7z^(3m/7)+7z^(4m/7)+z^m                   (7 | m).
```
No word of weight three or four lies in the kernel for m≥8. Check output parity is even. For a pair of distinct inputs the two translated supports overlap in at most two slots (including the collision of ±4 at m=8), so the check weight is at least four. A singleton gives check weight four. These are all the needed cases to prove distance five, with no finite exception replay.

## All minimum words once m≥13

An input of weight five cannot have output weight zero because the least positive kernel weight is ≥6. Even output parity leaves only singleton input or triple input with output weight two. Three length-four arcs occupy at most twelve edges of the clock. At m≥13, cut at an unused edge and unwrap the three translates. Their ordinary polynomial sum is gF. If it has exactly two terms, after removing its lowest monomial it is 1+X^L, with L>0. The cubic factor h=1+X²+X³ of g is irreducible (no binary root), and its nontrivial root has order seven in F₈. Thus L=7k. Ordinary division gives
```
(1+X^(7k))/g = q (1+X⁷+⋯+X^(7(k−1))).
```
These blocks are disjoint and have total weight 3k; triple input forces k=1. Conversely every cyclic shift of q supplies a minimum word by gq=1+X⁷. The shifts are distinct for m≥13 (a nontrivial stabilizer of a size-three support would make all three cyclic gaps equal, but these supports have gaps 1,2,m−3). Hence there are exactly **2m** weight-five words: m singletons and m lifted Fano lines. The Fano line here is also exactly the seven-point Paley difference set {1,2,4} shifted down by 1, not a claim about Hamiltonian path counts.

## Arbitrary fan-in by a cyclic distinct-difference set

Take w≥2 and pick an odd prime p≥w. Put a_i=2pi+(i² mod p), 0≤i<w. The positive differences a_i−a_j determine i−j, because the residue correction has absolute value ≤p−1 and successive coarse centers are 2p apart. Then reduction modulo p determines (i−j)(i+j), hence i+j mod p. This determines the ordered pair: 2 and i−j are units and i,j lie in [0,p−1]. The set has diameter <2p², so for m≥4p² all nonzero directed differences remain distinct modulo m.

Use one check per translate of this size-w set. Any two translates meet at most once. For t distinct input bits, the XOR weight is at least wt−2 binom(t,2): a site of multiplicity j contributes j−2 binom(j,2)≤j mod 2. Adding the t direct bits gives at least t(w+2−t)≥w+1 for 1≤t≤w. Larger t already suffice, and equality holds on singleton input. Any systematic distance-(w+1) bank whose check fan-in is ≤w must cover every flag at least w times, so it needs ≥m checks. Thus the displayed construction obtains **optimal 2m reads** for arbitrary w at all sufficiently large m, with an explicit quadratic threshold by Bertrand's postulate (p<2w for w≥2). Pairwise distinct differences are sufficient, not claimed necessary. Neither the cyclic detector nor its cost proves an arithmetic prime-triangle ascent.

## Archive draws

- [Alexander-style refinement towers](https://github.com/eliottcassidy2000/math/blob/e65c138ecabad9e009441a7bfcf1dff8b74fcb3d/research/tournament-spectrum-alexander-horned-refinement-towers.md): projecting to a quotient can hide nontrivial data. Here the identity gq=1+X⁷ forces every invisible word to descend to its exact period; the period map, unlike the homology shadow in that example, carries the entire kernel.
- [Noisy period-37 physical wires](https://github.com/eliottcassidy2000/math/blob/e65c138ecabad9e009441a7bfcf1dff8b74fcb3d/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md): costs are literal read counts. A fan-in bound gives an incidence lower bound, not permission to reread a physical flag or assume independent faults.
- [Seven-port Paley and carousel](https://github.com/eliottcassidy2000/math/blob/e65c138ecabad9e009441a7bfcf1dff8b74fcb3d/research/chan-pak-seven-port-quotient-signatures-paley-carousel.md): the Paley winning-difference set encodes the same Fano blocks as q. Neither its path-cover signature nor the carousel's follows from the Hamming kernel; that is a concrete limit on the transfer.
