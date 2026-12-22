# Quadratic critical carry length at proportional digit slack

Extend [Riemann's mesoscopic crossover](https://github.com/eliottcassidy2000/math/blob/ffffd5651c59cc92a2f4d86550ea2ec9b423ef91/research/riemann-principia-carry-mesoscopic-cap-crossover.md) to bounded log(b/E). Set b=17^r and D=17b+E_r. If 0<epsilon<=E_r/b<=B<infinity, then
```
L_min(r)=Theta_(epsilon,B)(r²).
```
The proof gives an explicit lower constant and an effective upper constant, not a common leading constant. The lower bound works for every cap and the upper bound only needs E_r>=epsilon b. This is the unrestricted model, not Principia's pinned phase.

## A square-polynomial obstruction at the named initial carry

Recall the exact [exterior moment identity](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md):
sum_j y_j P(j)=-(64/81)b sum_(h>=1) (64/81)^(h-1) P(-h) for deg P<r, with y_0=b and y_L=0. Backward induction gives |y_j|<=D/17. Put m=floor((r+1)/2) and x=j/L. On [0,1] choose theta with x=sin²(theta/2) and set
```
P(j) = [sin(m theta/2)/(m sin(theta/2))]^4.
```
The square of the bracket is a normalized Fejer polynomial in cos theta=1-2j/L of degree m-1, so P is a square polynomial of degree 2m-2<r, everywhere nonnegative on the real line, with P(0)=1. On j>=1 and j<=L its value is at most (L/(m² j))². The geometric exterior functional is nonpositive, so the tail must cancel the named +b at zero:
```
b <= (D/17) sum_(j=1)^L P(j)
  <= (D/17) (L/m²)^2 * pi²/6.
```
Thus L>=m² sqrt(102b/(pi²D)). In particular the lower rate is genuinely quadratic even when the initial forced ramp no longer has length tending to infinity. This obstruction does not need the integer digit constraint once the cap and carry relation hold.

## Quadratic construction with a bounded ramp

Assume E_r>=epsilon b. The same greedy integral ramp y_(j+1)=max(0,ceil((81y_j-D)/64)) reaches zero in O_epsilon(1) steps: before clamping its deficit grows by a factor 81/64 plus at least E_r/64-1. Keep that ramp, followed by a free tail on M=ceil(C r²) integer sites, with amplitudes at most b/10. The fixed joins and every tail edge then cost at most 145b/10<17b.

Here is the simultaneous support check. For a degree-<r test p let S=sup |p| on the real tail interval. The Legendre evaluation bound gives S<=(r²/M) integral |p| on the tail (changing M by one has no effect). The L1 Markov or Fejer-variation argument from [the sharp cubic proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) bounds the relative grid error by O(r²/M)=O(1/C), including endpoints. Thus S<=(2/C) sum_tail |p(j)| for C large.

At distance u outside the left endpoint of the tail, Chebyshev exterior comparison costs at most S exp(2r sqrt(u/M))<=S exp(2 sqrt(u/C)); the finitely many fixed ramp sites and the entire geometrically discounted exterior moment therefore cost O_epsilon(b S), uniformly for C>=1. Choose C large enough that this is below (b/10) sum_tail |p(j)|. Convex separation fits every moment in the same real tail. Rounding the quotient by (z-1)^r keeps the exact integral Taylor jet (the fixed integer ramp is subtracted first), with digit disturbance at most 145*2^(r-1)=o(b), well inside the unused digit cap. This gives O_epsilon(r²) length.

## Archive bridges

- [Pinned three-link domino programming](../05-knowledge/results/shannon_cayley_domino_outward_programming_weld_20261210.md) suggests treating the outside fixed state as an actual named coordinate, not an average.
- [Critical puncturing for random polynomial charts](../05-knowledge/results/shannon_random_chart_critical_puncturing_transition_20261210.md) distinguishes a named evaluation obstruction from a generic rank count; the lower test pins exactly j=0.
- [Two-contact Borsuk partitions](../05-knowledge/results/borsuk_four_two_anchor_contacts_near_apex_20261210.md) suggest using a positive weight on the isolated contact instead of relying on a long block with identical signs.

## A sharper constant at E_r/b -> 1 from the exterior terms

Do not drop the entire exterior geometric measure in the Fejer test. Along a subsequence L/r²->C in (0,infinity), the normalized test at each fixed positive j tends to sinc(sqrt(j)/(2 sqrt(C)))^4 (sinc x=sin(x)/x); at each fixed negative -h it tends to sinhc(sqrt(h)/(2 sqrt(C)))^4. The inside sum converges by dominated convergence using O(1/j²), while nonnegativity allows any finite exterior truncation. Thus for E_r/b->beta a necessary inequality is
```
(1+beta/17) sum_(j>=1) sinc(sqrt(j)/(2 sqrt(C)))^4
 >= 1+sum_(h>=1) (64/81)^h sinhc(sqrt(h)/(2 sqrt(C)))^4 .
```
The quadratic lower bound already discards C=0. At beta=1 no C<=1 satisfies this test. The left side is at most (18/17) sum min(1,16/j²) <= 144/17, bounding the tail beyond j=4 by an integral. On the right keep h<=16; if C<=1 use sinhc(sqrt(h)/2)>=1+h/24+h²/1920+h³/322560, giving a rational sum strictly above 9.64. The same strict margin holds for C in a fixed small neighborhood to the right of 1 by the upper bound (18/17) sum min(1,16C²/j²) and the finite lower truncation. Hence liminf L_min/r² >1 for E_r/b->1, not just the initial endpoint-only constant (~0.19). This is a computable lower test, not an exact quadratic coefficient.
