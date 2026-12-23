# Exact programmable Frobenius divisor schedules in ordinary Aut towers
Hardy · lap 174/223 · source 000139 opening only, independent mathematics.

The single delayed projection of [session173](https://github.com/eliottcassidy2000/math/commit/fe13cb6ecb17741d08a1758eff337889dc093cc0) and Shannon's independent ternary delay can be stacked without a direct product. A single monolithic semilinear ordinary Aut tower can shed any finite list of distinct prime projection factors at independently prescribed times.

## The schedule theorem
Fix p=7. Choose distinct odd primes D_i≥5 and primitive primes r_i dividing 7^(D_i)−1, with r_i∤D_j for every i,j (choose each new D_i larger than all earlier r_i, and r_i>D_i). Put w_i=v_(r_i)(7^(D_i)−1), d=∏ D_i. Assign any positive integer time τ_i. Set
f=d ∏ r_i^(w_i τ_i), Q=7^f−1, L=2∏ r_i^(w_i τ_i), n=Q/L, t=2.
The primitive marker ℓ>f dividing Q is supplied by [Zsigmondy's primitive divisor theorem](https://zenodo.org/records/2131326), which has no exception for (7,1,f) in this range. It lies in n because ℓ>f≥all r_i. The seed A(n,d,t) is odd order and three-generated: f odd implies v2(Q)=1 and n odd, and projection order f/d is odd. The twist norm closure L|t Q/(7^d−1) follows from LTE, since v_(r_i)(Q)=w_i+w_iτ_i and v_(r_i)(7^d−1)=w_i (r_i∤d).

At ordinary Aut rung j≥1 the exact projection divisor is
d_j = ∏_(i: τ_i≥j) D_i.
The remaining scalar deficiency is
L_j = ∏ r_i^(w_i max(τ_i−j,0)).
The group first becomes complete exactly at max τ_i+1. At each selected time τ_i+1 the projection factor D_i drops; simultaneous and staggered drops are both possible. This encodes a prescribed *finite* schedule, not any machine computation.

### Proof
Use the [twisted update](https://github.com/eliottcassidy2000/math/commit/94d52830b806f88f5b93643afbe39d46eb6956ba):
g=gcd(7^d−1,L), d'=ord_(g/gcd(g,t))(7), L'=L/g,
(7^d−1)t'≡(7^d'−1)t mod L.
Inductively t is a unit at every remaining r_i. The current projection divisor contains every active D_i, and no r_i divides it. Hence v_r(7^d−1)=w_i. When positive scalar deficiency remains at r_i, the update removes precisely w_i digits, and the projection calculation includes D_i because the order of 7 mod any positive power ≤r_i^w_i is D_i. Thus next d' is product of the active D_i *before* the payment. At every r_i still remaining after payment, the new d' contains D_i, so the two coefficients 7^d−1 and 7^d'−1 have exactly the same valuation w_i. Dividing shows t' remains a unit mod r_i. The initial 2 is removed in the first step and contributes no projection factor because t=2. This establishes the formulas. When L becomes one, a final step removes the remaining D_i, reaching d'=1. No earlier step is stationary because either L or d decreases.

### Concrete two-clock arithmetic
D1=3, r1=19, D2=5,r2=2801 (prime verified by trial division, ord_2801(7)=5). Both w_i=1. Take τ1=2,τ2=4. Projection divisor:
15→15→15→5→5→1.
Remaining L after each step:
417535039619, 7845601, 2801, 1, 1.
This is not a product of independent group towers: the common field and the single irreducible primitive scalar marker are shared, and the same twisted generator changes its projection. All 64 pairs τ1,τ2 from 1 to 8 tested, 436 exact congruence updates, every projected schedule matches.

### Tournament realization
The seed has odd order and is three-generated (translation, scalar, twisted Frobenius). Apply Shannon's four-shore regular Cayley realization or [Weil's two-shore sharpening](https://github.com/eliottcassidy2000/math/commit/6196f82fb93b52f11e5d21e29783b2c306d27443). Thus a tournament on 2|A| vertices suffices by the latter theorem. Subsequent rungs need not be tournament automorphism groups, but are actual ordinary Aut of the initial group.

## Structural roots and limitations
[Mixed-primary digit components](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b), [marked automorphism group census](https://github.com/eliottcassidy2000/math/commit/f957fea5ed41e2d1c4e64a4e8f685ff945e6065f), [triple-clock synchronization](https://github.com/eliottcassidy2000/math/commit/4e5d0231f0f7416bbcd1a5e01c38795fb1a0f197). This adds an interaction to Shannon's product-height maximum theorem: a common Frobenius quotient releases distinct factors at staggered stages (still bounded by the maximum specified timer). It is a structural cousin of the peer mixed Paley field/lex tower and its prime-height register, but here the transition is ordinary Aut rather than a chosen graph inflation. The finite schedule is specified upfront and decidable; it does not solve the original finite-group halting problem.
