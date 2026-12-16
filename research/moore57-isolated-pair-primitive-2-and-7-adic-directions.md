# Primitive rail directions distinguish exchange counts on isolated mixed pairs

Extend the [marked isolated-pair plane](https://github.com/eliottcassidy2000/math/blob/d66b43cb6ef4806b1dbcd9ad324fdfcc1fabe791/research/moore57-balanced-halves-no-clean-branch-at-least-35.md#a-named-integral-plane-at-an-isolated-mixed-pair). This calculation concerns an isolated mixed link in the **defect-support** graph of a hypothetical Moore marking. An isolated mixed link cannot occur with a clean branch, and none is asserted to exist here.

Let e∈{1,…,14} be its exchange count, d=gcd(14,e), u the endpoint coordinate, and X=14A for unshifted compressed adjacency A. On the saturated two-dimensional plane use basis u,w=Xu/d. The primitive operator Y=X/d is integral on that plane, with
```
Y u=w,       Y w=N u−b w,
b=14/d,      N=(10976−e(28−e))/d².
```
The rescaling is part of the marked observer; projective behavior modulo primes dividing d need not survive if one uses X instead.

**PROVED, complete direction table at 2 and 7.** A direction means a free rank-one direct summand preserved by Y over the ring modulo a prime power.
```
prime  condition                 directions mod p^k
7      e=7                       none at any k
7      e≠7                       exactly two at every k, lifted uniquely
2      e odd                     one at k=1, none at k≥2
2      e≡2 mod 4                 none at any k
2      e≡0 mod 4                 exactly two at every k, lifted uniquely
```
Thus divisibility by seven alone does not pick a single behavior: e=7 is the unique exchange count with an irreducible primitive direction test at 7, while e=14 gives two persistent directions. This is a different plane from the 29-row repeated-word plane.

**Proof.** The reduction of a projective fixed direction cannot be the line through u, since Y sends u to w. A generator can therefore be written xu+w. Its direction is invariant exactly when
```
x²−b x−N=0.
```
For 7∤e, b≡0 mod 7 and N≡(e/d)²≠0, so there are two simple roots. At e=7, (b,N)=(2,221) and the discriminant 888 is 6 mod 7. At e=14, (b,N)=(1,55) and the discriminant 221 is 4 mod 7. The two-root cases lift by Hensel.

For e even the number b is odd, and N modulo 2 equals the parity of e/2 (after canceling the factor 4, division by any remaining odd square does not change this). The two possible polynomials mod 2 are x(x+1) and x²+x+1. For e odd, b≡2 mod 4 and N≡1 mod 4, so the unique mod-2 root x=1 cannot lift: for either odd x the left side is 2 mod 4. This is a ramified obstruction, not a second projective root that an unsigned observer happened to miss.

The distinction is analogous to keeping depth when comparing the [9/16 and 9/4 projective card multipliers](https://github.com/eliottcassidy2000/abstract-structures/blob/bc7d6d380307ccd0d726bc58d20b4f14a01d636f/abstract-concepts/wheel-width45-all-characteristics-and-petersen-card-lifts.md); there is no identification of the two operators. It supplies a marked diagnostic for the isolated pairs still possible near the [35-link boundary](https://github.com/eliottcassidy2000/math/blob/8bf2dee9e4feaf5d5100c1db35ca3f35dae36437/research/moore57-clean-half-fiber-floor-thirty-five.md), not a proof that an exchange count is globally forced.
