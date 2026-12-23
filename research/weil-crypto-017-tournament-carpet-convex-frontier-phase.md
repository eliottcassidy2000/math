# Exact convex frontier and log-periodic curvature of the four-type tournament carpet

Session 121/223, [pinned 000017 index overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000017-index-of-encryption-and-complexity-notes/README.md). This is independent exploration of an ordered family of mathematical objects, not encryption design or complexity reductions.

Prior session gave an exact self-affine Sierpiński carpet for recursive lex composition of the four size-four tournament types, coordinates
 X=sum_(j>=0) t_j/16^j, Y=sum_(j>=0) c_j/64^j,
 digits (t,c) in {(0,0),(1,1),(1,-1),(2,0)}.
Determine the entire convex frontier, including its exact discrete-to-continuous singularity and relation to the unrestricted tournament hull.

Let A=16/15,B=64/63. **The upper convex-hull boundary** has right vertices
 (X_k,Y_k)=(A(1+16^-k), B(1-64^-k)), k=0,1,...,
 accumulating at the top (A,B), and reflected left vertices (2A-X_k,Y_k). Lower boundary is its Y-reflection. Every listed finite-index vertex is an actual infinite lex word (k positive-chirality digits, then all maximal triangle digits on the right, or zero triangle digits on the left).

Proof: maximize uX+vY for u>0,v>=0. Each depth independently maximizes the scalar u 16^-j t+v 64^-j c. The only undominated digits are (1,1) and (2,0); the former wins precisely v/u>4^j. Thus any supporting functional selects an initial chirality prefix and then a pure triangle tail. A tie permits the neighboring edge segment. Reflect x and y for other quadrants; horizontal and vertical directions give the endpoint limits. The compact convex hull is determined by all its supporting functionals, so the polygonal accumulation curve is exact.

At finite depth r there are exactly 4r exposed vertices of the convex hull of the 4^r words: upper right k=0..r,
 X_(k,r)=A(1+16^-k-2*16^-r), Y_(k,r)=B(1-64^-k),
 with left reflection about A(1-16^-r) and bottom reflection. Adjacent slopes on the infinite right boundary are -4^-k, not an approximation.

## Discrete-to-continuous 3/2 singularity, exact phase
At every right vertex, B-Y_k = B ((X_k-A)/A)^(3/2), since 64=16^(3/2). Between vertices the deficit is its linear chord interpolation. If x=(X-A)/A and x=16^-k u with 1/16<=u<=1, the ratio of actual frontier deficit to the smooth 3/2 power is exactly
 
 (21u-1)/(20 u^(3/2)).
 
It equals one at both ends and peaks at u=1/7, value 7sqrt(7)/10 (differentiate). Thus the frontier is not simply a power curve: it has an exact bounded log-periodic phase with factor16 spatial recurrence. This is another literal appearance of a 7-mark in a structure generated from four tournament types, with no asserted Paley/Fano equivalence.

Integrating linear segments yields full convex hull area
 4 [ A B - (65/126)*(1024/1023)] = 34816/15345.
Indeed on each right segment width=16^-k, mean height= B - (65/126)64^-k. The carpet itself has area zero (dimension<1), a concrete distinction between the physical recursive spectrum and its positive-area convex relaxation.

## Quantify the gap to arbitrary tournament geometry
Convert back to triangle density tau=t/binom(n,3) and chirality density gamma=C/binom(n,4) as n=4^r→infty. The exact recursive maximum is gamma_max=(24/256) B=2/21 at tau=(6/64) A=1/10. The unrestricted maximum is 27/256 at tau=(3/4)^3/4=27/256 (different statistic, coincident value from prior formulas); their difference is 55/5376. The restricted factor family thus misses a definite part of the unrestricted feasible hull. No inference about all metagraph nodes follows from its recursive elegance.

Exact finite verification: integer convex hull of every word through depth8 (65536 final words), using BigInt orientation determinants. Vertex counts 4,8,12,16,20,24,28,32 exactly. All formulae analytic; no fitting.

## Archive roots
- [four-type carpet](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-016-lex-tournament-chirality-sierpinski-carpet.md): exact recursive physical support, now its convex frontier is solved.
- [unrestricted triangle–chirality hull](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-015-tournament-cycle-chirality-convex-hull.md): supplies the genuine comparison and gap between restricted vs arbitrary geometry.
- [Gilbreath Sierpiński radial staircase](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_gilbreath_sierpinski_radial_staircase_panel_moments_20261214.md): positive-area cover can hide a sparse physical occupied set, exactly the distinction demonstrated by our carpet and convexification.
- Peers' golden renewal tail phase calculations provide a structural analogue of the bounded oscillatory coefficient, here it is a closed-form geometric chord phase and not a statistical fit.

No encryption, prime-gap, A000568, or unrestricted Chan–Pak claim.
