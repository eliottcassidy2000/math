# The Mondrian near-square frontier with prescribed prime valuations

The unmarked [24-tile frontier](mondrian-24-exact-near-square-budget-frontier.md) eventually uses gap one after factoring out its physical gcd 24. A marked version fixes the horizontal and vertical **scale multipliers**' valuations at any finite bank of primes. The result below is deterministic for a *fixed* layout and a *fixed* prime bank. It is an independent counterpart to the valuation-sensitive tail of the [growing square ladder](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md), not a statistical estimate for that different experiment.

## Exact feasible gaps and their phase classes

Let the primitive aspect reduced to lowest terms be a:b (a=672, b=275 for the 24-tile board). Fix v_p(s)=u_p and v_p(t)=v_p for primes in a finite set F. Write
```
S=product p^u_p, T=product p^v_p,
alpha_p=v_p(a)+u_p, beta_p=v_p(b)+v_p,
g=gcd(aS,bT)=product p^min(alpha_p,beta_p),
epsilon=2 if 2 is in F and alpha_2=beta_2, else 1.
```
(The product for g is over F because a,b are coprime.) A positive reduced gap d=|as−bt| is realized by infinitely many legal nonsquare canvases **iff** d=g c, with c a positive integer such that

1. every prime in F with unequal alpha and beta is coprime to c;
2. if 2 lies in F and its levels agree, c is even.

In particular the eventual winning gap is **d*=g epsilon**, not generally one. Gap one survives precisely when no marked prime divides both sides and there is no balanced dyadic pin. For the 24-tile board the physical gap is 24d*.

To prove this, put s=Sx and t=Ty and require x,y to be units at every marked prime. Divide the signed equation by g:
```
A x − B y = ±c, A=aS/g, B=bT/g, gcd(A,B)=1.
(x,y)=(x0+B k, y0+A k).
```
For an unequal-level prime, one coefficient is zero mod p; one variable is forced to be a unit precisely when p∤c, while the other excludes one phase k mod p. For a balanced prime, both coefficients are units; the two phases making a variable zero coincide iff p divides c. Thus the exact count of acceptable phases mod p is p−1 for an unequal prime passing its test, p−1 for a balanced prime dividing c, and p−2 for a balanced prime not dividing c. In particular the odd balanced primes impose no obstruction, but at a balanced 2 an odd c kills all phases. Chinese remaindering multiplies these counts, for each sign. This also gives the natural density of feasible **gap integers**: (g epsilon)^−1 times the product of (1−1/p) over the unequal primes. It is not the density of rectangles weighted by area.

Each allowed phase gives infinitely many positive solutions. For a fixed nonzero gap each forbidden affine ratio s/t can delete at most one positive solution across the two signs: the ratio fixes the sign and the equation then fixes the common scale. Only finitely many ratios are forbidden by the [divisor reflection test](mondrian-24-affine-shape-collision-spectrum.md). Moreover, if a prime outside the tile area's support has unequal pinned valuations of s and t, every ratio in this marked bank is automatically clean. No ratio wall has a valuation there.

## Eventual frontier with an explicit stopping rule for larger gaps

Let K=ab and budget P=st≤N. Among minimum-gap legal canvases let m be the largest affordable short-side mark min(as,bt) and let the next affordable-at-a-larger-budget mark be m'. Both signs have P=m(m+d*)/K, so maximizing m exactly minimizes error among these canvases. The sequence of marks has bounded spacings after the last wall deletion. Specifically, set R=product_{p in F} p. In one surviving phase the increment when k advances by R is H=aS bT R/g. Once past the finite wall deletions, m'≤m+H.

A larger gap is at least d*+g. It would have to compete against error d*/m using a short-side mark less than sqrt(m'(m'+d*)), because budget has not reached the next minimum-gap mark. The strict inequality
```
m > d* (H+d*)/g
```
suffices to rule it out, since sqrt(m'(m'+d*))≤m+H+d*. Thus the minimum-gap lines give every optimum past an explicit threshold; the finitely many earlier budgets need not obey the rule and may be searched separately. For fixed marks the asymptotic aspect error is d*/sqrt(KN)+O(1/N), since m differs from sqrt(KN) by O(1).

## Two dyadic checks on the 24-tile layout

- Require s odd and v₂(t)=1. Then the levels are (5,1), g=2 and d*=2. The least marked candidate for −2 is (9,22), but that ratio hits a rotated pair. The first legal d=2 canvas has (s,t)=(541,1322). Derive the negative-sign lattice from (9,22) with step (275,672), retaining even phases, and the positive-sign lattice from (266,650), retaining odd phases. The next allowed negative pair is (559,1366). Thus an arithmetic phase can survive and still be deleted by a physical rotation wall.
- Require s odd and v₂(t)=5. Now the levels are (5,5), and d*=2^6=64 (physical gap 1536). For the negative sign solve 21s−275(t/32)=−2: (13,32) is already legal. Normalized gap 1 would require a difference of two odd integers to be odd and is impossible, regardless of layout. The [public coordinate certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv) confirms 9/22 is a wall, while 541/1322 and 13/32 are not.

Equal valuation is exactly where a parity mark becomes indispensable: mere divisibility certifies the same gcd but not the set of outcome gaps. This is the two-coordinate affine analogue of keeping the extra parity states in the ladder. There is no implication that actual consecutive prime-gap streams realize these affine residue choices, or that they yield a Gilbreath proof.
