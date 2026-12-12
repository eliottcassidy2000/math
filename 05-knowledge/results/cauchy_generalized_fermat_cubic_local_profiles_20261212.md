# Cubic Fermat failure with every prescribed finite quadratic local profile

**Exact partial result for the [generalized Fermat classification](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/2aea2780679007b2e8c006c459d6f8839903fb2d/generalised-flt.md); the classification over arbitrary number fields is still open.** Let $F$ be any number field. At any finite set of places of $F$, prescribe arbitrary quadratic étale local algebras (split is allowed). There are infinitely many quadratic extensions of $F$, with jointly independent quadratic characters, realizing that entire prescribed profile and carrying a nontrivial solution of $x^3+y^3=z^3$. In particular there is no finite list of local quadratic conditions which, when attained by some quadratic extension, certifies that exponent three has no solution in every extension with that data.

## Explicit family and its local read

For $u\in F\setminus\{0,1\}$ set $D(u)=3(4u^3-1)$. Wherever $D(u)$ is nonsquare, take $L=F(\sqrt{D(u)})$. Then

$$
 x=(3+\sqrt{D(u)})/6,\qquad
 y=(3-\sqrt{D(u)})/6,\qquad z=u .
$$

Here $x+y=1$ and $xy=(1-u^3)/3$. Hence $x^3+y^3=1-3xy=u^3$. Exclude the finitely many $u$ with $u^3=1$ (as well as $u=0$) to keep all three coordinates nonzero. Denominators can be cleared in $L$.

At a nonarchimedean completion $F_v$,

$$
 D(u)=12u^3\left(1-\frac{1}{4u^3}\right).
$$

For $u$ of sufficiently negative valuation the parenthesis is a square, including at dyadic places: if the correction has valuation greater than $2v(2)$, Hensel's lemma at $1$ applies. Consequently $[D(u)]=[3u]$ in $F_v^\times/F_v^{\times2}$. To realize any prescribed class $[a_v]$, choose $u$ locally near $(a_v/3)\pi_v^{-2j}$ with $j$ sufficiently large, where $\pi_v$ is a uniformizer. This describes a nonempty open target, not just a valuation parity. For a real place choose $u$ sufficiently large positive or negative according to the desired sign; at a complex place there is only the split class. Weak approximation in $F$ meets these open targets simultaneously, while avoiding finitely many excluded inputs.

To construct a jointly independent sequence, at each step take a fresh nonarchimedean place outside the prescribed set and outside all previous ramification, and prescribe a class of odd valuation there. The new class is nonsquare and no previous product can equal it, by the parity at that fresh place. This gives arbitrarily many independent classes and hence an infinite family by iteration. No restriction is asserted on ramification at other unmarked places.

## Exactly what the cubic parameter captures over the rationals

Over $\mathbf Q$ one can also recover the classical rational-parameter criterion for the exponent-three part. A nontrivial quadratic point of the smooth projective Fermat cubic and its conjugate are distinct projective points. Their secant is defined over $\mathbf Q$, and its third intersection is rational. The classical exponent-three theorem says the rational points are the three coordinate-zero points. After permuting the coordinates in the symmetric equation $X^3+Y^3+Z^3=0$, arrange the rational point to be $[1:-1:0]$. The secant then has $X+Y=cZ$. It cannot have $c=0$, since that line meets the cubic only at the flex; hence normalize $X+Y=1$ and write $u=-Z$. The quadratic coordinates then have discriminant $(4u^3-1)/3$, the same squareclass as $D(u)$. Conversely the explicit family gives all such pairs. This secant parameter is classical (Burnside); the finite-local-profile statement follows from its squareclass at the pole.

A local profile does not determine global membership in this family. Nor does this describe all higher-exponent failures: the secant argument uses the degree-three curve. For comparison, [Freitas–Siksek](https://msp.org/ant/2015/9-4/ant-v9-n4-p03-s.pdf#page=3) exclude exponents at least four for specified real quadratic fields by attaching a Frey curve, lowering its level, then eliminating the finitely many resulting Hilbert modular data. Their stated theorem expressly separates exponent three; applying its higher-exponent result to cubic fibers would be an invalid transfer.

## Three archive cuts

- [Quadratic cup selector and auxiliary prime](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/05-knowledge/results/habiro_quadratic_cup_selector_zero_or_one_auxiliary_prime_20261210.md): prescribing squareclasses and controlling the exact outside ramification budget are separate. This proof adds a fresh odd prime to guarantee independence but does not claim it is the only outside ramification.
- [Catalan marked-root cover](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/01-canon/theorems/THM-3555-catalan-thickening-universal-cubic-root-cover.md): preserving the root upstairs makes the collision visible; in the Fermat cubic the two marked secant roots, not their unordered sum, determine the quadratic field. The cubic Catalan Jacobian statement does not transfer to this quadratic cover.
- [Tate valuation-axis rank](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/05-knowledge/results/riemann_absolute_tate_axis_rank_descent_20261210.md): a desired valuation per place is not normally a complete local coordinate. Here the dominant cubic monomial gives the entire squareclass map, so weak approximation applies to open targets without asserting actual global surjectivity of $u\mapsto[D(u)]$.

**Next test.** Impose a global height or ramification-budget cutoff on the same family; finite-local surjectivity then no longer decides whether any admissible parameter survives. Keep the exponent-three field criterion, higher-exponent exclusions, and complete field classification separate.
