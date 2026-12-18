# Prime-field blind spots have an exact integral lift depth

The [326-slot Chernick construction](https://github.com/eliottcassidy2000/abstract-structures/blob/feedaa5f245c60ddfaec73f988701099f723b1a4/abstract-concepts/prouhet-sixth-moment-326-slots-frobenius-obstructions.md) and [Gloden's quartic-visibility example](https://github.com/eliottcassidy2000/math/blob/9dda2fdb85231951b7cb443649763111c4190342/research/ramanujan-prouhet-degree-six-sharp-142-mark-library.md) distinguish integer radices from radices over extensions of the residue field. The same norms compute exact *congruence depths* after such a root becomes visible.

## Local theorem

Let Q be the small stencil's divided polynomial, let s be a prime step, and let p differ from s. Assume that the integer resultant of Q and the s-th cyclotomic polynomial is not zero. Factor the reduction of that cyclotomic polynomial over F_p. Its factors are simple, all of degree d=ord_s(p); each factor g lifts to an unramified factor over Z_p. Pick one root a_g of the lifted factor and set m_g=v_p(Q(a_g)), with v_p(p)=1. It is a finite nonnegative integer, independent of the root chosen within its Frobenius orbit. Then

    v_p(Res(Q, Phi_s)) = d * sum_g m_g.

For a finite extension K/Q_p with residue degree f, ramification index e and uniformizer pi, consider the simultaneous congruences Q(b)=Phi_s(b)=0 mod pi^n among b in O_K/pi^n. If d does not divide f there are none. Otherwise exactly

    d * #{g : e*m_g >= n}

residue classes satisfy both. In particular, if the norm valuation is positive and equals d, the first residue-field obstruction is a single Frobenius orbit, and it is visible mod p but **cannot lift to mod p^2 in any such extension**, even ramified ones. In a ramified uniformizer it persists exactly through precision e. This distinguishes each orbit's transport from the aggregate characteristic alone.

## Proof

Over an unramified splitting field, take the product of Q evaluated at all primitive s-th roots. Valuation is additive and constant on Frobenius orbits, giving the first formula. Over K each residue root lifts uniquely to an actual root a by Hensel's lemma, since s is a unit and the roots are simple. Moreover Phi_s(b) is zero mod pi^n exactly when b agrees mod pi^n with one such root; locally Phi_s(b)=(b-a) times a unit. In that class Q(b) is congruent to Q(a) mod pi^n. Each viable root contributes exactly one class and its valuation is e*m_g, proving the second formula. Modulo p^2 means modulo pi^(2e); this explains why ramification does not bypass the p^2 obstruction. For a product with distinct prime steps, the other geometric factors are units in this primitive-s disk: a nontrivial residue root cannot have a different prime multiplicative order. At b=1 the possible p=s collision is a separate ramified step case. In the examples below all norms exclude that characteristic for their own step.

## Applications

Use the exact norm tables in the linked sources. For Chernick (s,p)=(41,3),(43,2),(149,294214778371), the positive norm valuations equal 8,14,2 respectively, each equal to its Frobenius orbit degree. Once the residue degree is a multiple of the respective number, there are exactly 8,14,2 classes at every uniformizer precision 1 through e, and zero at every deeper precision. For Gloden at (53,23), 23^2=-1 mod 53 and the norm is 23^4, so exactly four residue classes persist through e, and none through e+1. This is not merely a test at a few integer radices: it gives the complete tower of lifts at those characteristics.

The mechanism is the marked-overlap phenomenon: recording only an unordered norm loses the orbit split unless supplemented by the residue degree and, when the valuation exceeds one orbit's cost, the individual summands. It does not construct absolute shtukas or estimate actual prime-tuple cancellation.

## Negative control: even norm and nullity together need not determine the lift tower

At (s,p)=(7,2), the orbit degree is 3. Modulo 8, Phi_7=(z^3+6z^2+5z+7)(z^3+3z^2+2z+7). The monic cubics reduce to the two distinct irreducible cubic factors modulo 2. Let G=z^3+6z^2+5z+7. Compare the two divided-polynomial model probes Q_1=4 and Q_2=2(G+4); this comparison is not a claim that those probes are binary stencils. On the first Hensel factor G evaluates to zero modulo 8, and on the second it is a unit. The orbit depth multisets are therefore (2,2) versus (3,1). Both have norm valuation 12 and mod-2 kernel dimension 6. Over the unramified cubic extension the numbers of surviving residue classes at precisions 1,2,3 are respectively (6,6,0) and (6,3,3). The missing datum is the distribution of valuation across the marked orbits, not another unmarked total. Equivalently it is the multiset of elementary-divisor exponents of multiplication by the divided polynomial in the unramified cyclotomic order, each orbit exponent repeated three times.
