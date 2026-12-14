# One unmarked quintic moment mod p² decodes the signed elliptic trace

2026-12-14. The [quintic wheel and Bring quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md) shows that image size sees an elliptic trace together with branch corrections. The [two-extension-field read](https://github.com/eliottcassidy2000/math/blob/cd07650a2fa5cded4b0a2be15a6e549b803f220e/research/gauss_gilbreath_quintic_wheel_bring_elliptic_trace_20261214.md) decodes the signed trace over F_p and F_(p²). Here **one scalar in the ring Z/p²Z**, with no branch marks and no extension-field counts, already suffices. Unlike mere support, equal-output triples record multiplicity.

Let p>5, F(x)=x⁴(x+1), and M_j(e) count ordered j-tuples modulo p^e with one common F-value; repeated tuple entries are included. Write g_i=gcd(i,p−1), I_i=[p≡1 mod i], and K for the number of roots modulo p of z³−3z²+8z−16 (K∈{0,1,3}). Let a_p be the trace of the quotient E: Y²=X³−35X²+400X−1600, the elliptic curve in the atlas derivation. Put
```
U = M_3(2)/p − 2p² − 8p + 1 + 3(g_4+g_5) + 12(I_4+I_5).
```
Then **U = 3(p−2)K − a_p**. Take the centered representative of −U modulo 3(p−2) to get a_p: Hasse gives 2√p < 3(p−2)/2 for p≥7. After that, solve for K. The same scalar therefore recovers 1−a_p T+pT², the fourth power for Bring's curve, and the wheel weight from the atlas formula. For example, p=7 gives M_3(2)=1099 and U=13. Centering −13 mod 15 gives a_7=2 and K=1.

## Separate the finite-field count from the ring lift

Write T_j for the number of ordered distinct j-tuples in one fiber mod p. The rational pair chart y=tx on x≠0 gives T_2=p+2−g_4−g_5: solve x(1−t⁵)=t⁴−1, exclude the union of the root sets of t⁴=1 and t⁵=1 (meeting at 1), then add the off-diagonal pair (0,−1). For triples, use the [atlas branch table](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md). Above the unramified base the elliptic curve parametrizes ordered distinct triples. The infinity and zero corrections are 12I_5 and 3+12I_4, with no distinct triple in the zero fiber. At the nonzero critical value there are K simple roots and one double root. For K=0,1,3 the compact cover contributes 0,3,33 points there, whereas the original distinct triple count is 0,0,24. The difference is 3K. It follows that
```
T_3 = p−2−a_p−12(I_4+I_5)−3K,
M_3(1) = p+3T_2+T_3.
```

Now lift to p². An ordinary residue root supplies exactly one preimage at each of the p target lifts. Each critical residue root supplies p preimages at a single target lift, and none at the others, by Taylor expansion: its first derivative vanishes mod p. The critical target mod p is different for the two critical roots. In a disk with S simple roots and one critical root, the change relative to multiplying the original cubic moment by p is exactly
```
(S+p)³ + (p−1)S³ − p(S+1)³ = p(p²−1) + 3S p(p−1).
```
Use S=1 at zero and S=K at the nonzero critical value. Combining the identities gives U as stated. This lifts in a residue **ring**; F_(p²) is a different experiment. The quotient identification itself is the one in the atlas, compare [Braden–Disney-Hogg, §4.5](https://link.springer.com/article/10.1007/s40879-023-00706-0).

## Why pairs never see the trace in this tower

At every p^e the regular-root baseline is p^(e−1)M_2(1). In the two critical disks replace the residue critical root by its branch multiplicity. In the zero disk a source coordinate x(1+x)^(1/4) turns the critical map into the fourth-power map; in the other disk the quadratic term is a unit and the same local-root argument gives a unit times the square map. In a disk with S simple roots, the linear term in the expansion of the square gives no net correction: the marked multiplicities sum to p^(e−1), as before. Therefore
```
M_2(e)=p^(e−1)(p+T_2) + A_(4,2)(e)−p^(e−1) + A_(2,2)(e)−p^(e−1),
A_(r,2)(e)=p^[2(e−ceil(e/r))]
          + gcd(r,p−1)(p−1)p^(e−1) Σ_(s≥1, rs<e) p^((r−2)s).
```
The branch formula is the [tame marked moment](https://github.com/eliottcassidy2000/math/commit/54470e6e538721d7307c7307c975eee7e35b34d7), applied to the two good-prime disks. For s below the last valuation, two uniform units have the same r-th power at the reduced precision in gcd(r,p−1) ways for every first unit; for the last valuation both inputs go to zero. No elliptic term and no K appear in this second-moment tower. This is a distinction between **moment orders**, not a claim that arbitrary data about the pair curve could not be supplemented by other observables.

Direct replay compared the scalar modulo p² against the elliptic curve and the branch cubic for all 93 primes 7 through 503, including all three values of K. No conclusion about consecutive primes is made.

## Archive cross-reads

- [Cubic prime-power collision law](https://github.com/eliottcassidy2000/math/blob/6e841f7194ed667b44e1a62fd5c34f49f377dc7a/research/gilbreath-cubic-wheel-exact-prime-power-collision-count.md): the second moment detects a transverse critical intersection, but the quintic second-moment tower misses the elliptic trace.
- [Catalan private prime rows](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/catalan-signed-class-prime-budget-and-unbounded-examples.md): choose a spacing where encodings are distinguishable; here Hasse bounds the fine correction inside a single centered interval.
- [Tournament determinant quotient kernel](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/tournament-trace-determinant-quotient-kernel.md): an aggregate can retain trace information once its exact arithmetic readout is understood. The present cubic moment is not a tournament trace and does not make a simultaneous Frobenius model across primes.
