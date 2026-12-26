# Minimal finite quotient-color calibration of a bounded-error Collatz structural map

Continue [L99–L102 raw residue calibration](https://github.com/eliottcassidy2000/each-problem/commit/40df06756b7634ca811147131ba013768c5c6a34), which compares physical parity and bounded Ax2 error C with raw ternary resolution Q=3^K. This gives a finite *palette* tensor weaker than reading raw edges individually, and an exact minimum alphabet for this kind of calibration. It is not a finite sample certificate of convergence.

Let T0 be the genuine shortcut map, T0(n)=n/2 for even n, (3n+1)/2 for odd n. Work on the positive integers with actual input parity and integer geometric error C≥1: |T(n)−n/2|≤C on evens, |T(n)−3n/2|≤C on odds. Because T(n) and T0(n) are integers, both bounds imply |T(n)−T0(n)|≤C (odd branch first gives C+1/2). Suppose the raw level-Q BX congruence is correct, so T(n)≡T0(n) mod Q. The peer theorem obtains rigidity when C<Q.

## Sharp supplemental alphabet

Put h=floor(C/Q), L=h+1. On target integers use the supplemental quotient color
    c(y)=floor(y/Q) mod L.
Require c(T(n))=c(T0(n)) for every n. Then T−T0 is a multiple Qj with |j|≤h; quotient-color equality forces L|j. Hence j=0. Thus the full arithmetic map is fixed by L colors in addition to the raw residue. If the initial raw register is omitted, take Q=1 and C+1 colors. One can encode the supplementary L colors with ceil(log_2 L) exact binary read channels.

**Minimality among all supplemental target palettes, not just periodic colors:** assume L'≤h. On any one residue ray choose h+1 consecutive integers i_0,i_0+Q,...,i_0+hQ, with i_0 arbitrarily large. Some two i<j have the same color; 0<j−i≤hQ≤C. Starting from T0, transpose only the two even-source images at 2i and 2j:
    T(2i)=j, T(2j)=i.
All other edges are genuine. The modified edges respect raw Q congruence and the supplementary color; the even reverse image map remains bijective, odd images unchanged, actual parity unchanged, and the Ax2 bound is respected. As in the peer finite-edit argument, Ax1–Ax3 and raw BX through K are preserved (increase the itinerary count constant by at most 2). Choosing i,j large leaves the ordinary 1↔2 cycle intact. Thus no smaller arbitrary palette can force the genuine map. No claim that all-coloring collisions necessarily produce fixed points. For the periodic insufficient quotient palette of L'≤h colors, choose i=QL', j=2QL'; then i and j have equal color and the same raw residue, the transposition produces a new fixed point at 2i. This recovers the sharp planted-attractor obstruction.

## One finite transport tensor, not a list of all edges

Apply any probability weights a_n>0 to the positive input integers (for instance a_n=2^(−n)). Define a finite L×L read
    M_(r,s)=Σ_n a_n 1[c(T0(n))=r, c(T(n))=s].
The named calibration condition is simply Tr(M)=1, since every entry is nonnegative, total mass is 1, and every input receives strictly positive mass. In conjunction with the existing raw Q condition and bounded error, this forces T=T0. It is one finite alphabet cross-moment, not the raw edge table. A single real exact contraction is enough mathematically, but it has full-support infinite-domain information; it must not be confused with finitely many inspected inputs or a finite-precision measurement. The row coordinate names the predicted arithmetic color, so the condition is not invariant under arbitrary structural relabeling.

If weights are geometric, any first mismatched input at n≤N creates off-diagonal mass at least 2^(−N). Hence a certified error strictly smaller than 2^(−N) identifies the first N edges, given raw Q and the same C bound. Conversely swapping a sufficiently remote pair with different quotient colors (adjacent Q-ray entries) changes the tensor by arbitrarily small mass. All finitely precise tensor estimates and asymptotic unweighted edge-count frequencies are compatible with a remote arithmetic defect. This is the exact boundary between a finite named alphabet and finite sampled evidence; calibration is still an additional arithmetic hypothesis, not a deduction from the counting wall.

A branch-specific variant has independent alphabets for the normalized even and odd predecessor coordinates. In the raw level-one odd case, the target is of form 3k+2, so an error ≤C corresponds to integer shifts of the normalized index at most floor(C/3). The unified quotient-color proof already handles this through Q and does not need any separate odd-predecessor multiplicity assumption for rigidity.

## Replay

620 pairs of (Q,C) for Q in {1,3,9,27,81}, 1≤C≤5Q+3, check all quotient phases and every allowed displacement: 733259 exact named cell comparisons.
```python
N=0
for Q in (1,3,9,27,81):
 for C in range(1,5*Q+4):
  h=C//Q;L=h+1
  for r in range(Q):
   for z in range(L):
    for t in range(-h,h+1):
     a=r+Q*(z+L);b=a+Q*t
     assert (((a//Q)%L)==((b//Q)%L))==(t==0)
     N+=1
assert N==733259
```

## Archive connections

- [Pinned Plasma L99](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/g2_divergence/kl/L99_sw_full_package/_proof.md) distinguishes transported tracks and raw coordinates. [Finite raw calibration](https://github.com/eliottcassidy2000/each-problem/commit/40df06756b7634ca811147131ba013768c5c6a34) is the primary arithmetic input.
- [Period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates a congruence clock from the literal quotient coordinate. The finite quotient palette retains exactly enough information to exclude the allowed nonzero displacement.
- [Double protected thin word count](https://github.com/eliottcassidy2000/math/commit/25ca6ed5f3882940ddf261c21e1b6136df261cf2) likewise shows a named physical carrier can restrict an otherwise plausible modular marginal.
- [Named overlap and singular lifts](https://github.com/eliottcassidy2000/math/commit/10d892139af6cdf936ae5b35fbcad7489f469dbe) retain physical residue data, but none of the finite tensor calibration or rank tests proves ordinary Collatz convergence. A noninjective size map would instead yield arithmetic semiconjugacy, not equality of map domains.
