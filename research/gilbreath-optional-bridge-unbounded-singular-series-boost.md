# The optional prime in the five-gap bridge has an unbounded singular-series boost

For bridge B in the [exact wheel phase ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/e51acff6ff215236078ed018d6be555bb15479ec/research/gilbreath-bridge-exact-wheel-phase-fibers.md), the optional interior site survives between a sixth and a quarter of the five-prime wheel phases. That fraction has no uniform analogue for the all-prime normalized local factor.

Put s=12j, q=2^s, and form the twelve marked half-offsets
```
H = {0,1,7,q+9,q+11,q+15,q+20,q+21,q+27,q+29,2q+31,2q+35}.
u = q+17.
```
Let R_s be the ratio of the usual Hardy–Littlewood singular series for the physical offsets 2(H∪{u}) and 2H. This is a number defined by local counts; no Hardy–Littlewood asymptotic is assumed. Then R_s is bounded below by an absolute positive constant, but unbounded as s runs over multiples of 12. In contrast, the Cesàro mean of log^+ R_(12j) is bounded. Thus a finite wheel fraction can be uniformly bounded while the normalized add-one-site factor has rare unbounded boosts.

## Factor the local comparison by exact collisions

At an odd prime p let ν_p be the number of marked residues and ε_p=1 if u gives a new residue, otherwise 0. The local ratio is
```
(1−1/p)^(-1) · (1−ε_p/(p−ν_p)).
```
At 2 the ratio is 2. The finite wheel count gives a uniformly positive factor for p≤13. For p≥17 the noncollision term is 1−ν_p/((p−1)(p−ν_p)), so multiplying these factors, even over all p≥17, stays above a positive constant, using ν_p≤12. A collision gives the gain (1−1/p)^(-1). At p≥17 it occurs exactly when p divides
```
(q+17)(q+16)(q+10)(q+14)(q+18),
```
since the other seven differences have no prime factor above 13. This also proves convergence for each fixed s.

## An unbounded common collision packet

There is a positive-density class of primes with p=17 mod 32, p=2 mod 3, and 2 not a fourth power modulo p. To see this, use the [Chebotarev theorem](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf) in the Galois compositum of F=Q(ζ_32), Q(ζ_3), and Q(2^(1/4)). The fourth root is not in F, since the real field it generates is not normal over Q, while every subfield of F is. Its square is in F. Over the automorphism ζ_32↦ζ_32^17, which fixes √2 and i, take the lift that negates the fourth root. The resulting field before ζ_3 is ramified only at 2, so the mod-3 restriction is independently realized. These actions are invariant under conjugation: on the fourth root this follows because the chosen lift fixes i and negates the root, while every conjugate of the root is i^j times it. On the two cyclotomic factors it follows from abelianness. In particular this is a singleton Frobenius class in a group of size 64.

Each such prime has ord_p(2)=8b_p with b_p odd and 3∤b_p: the prime has v₂(p−1)=4 and 2 is a square but not a fourth power. For any finite subset of these primes, take an odd L divisible by all b_p and with L≡2 mod 3. Then s=4+4L is a multiple of 12, and 2^(s−4)=−1 at every chosen prime. This forces q+16 to vanish at all of them. Their reciprocal sum diverges by Chebotarev and partial summation, so their normalized product diverges as the finite packet grows.

## Why the average logarithmic fee stays bounded

For p≥17 the order t_p of 2^12 modulo p is at least log₂(p+1)/12, since p divides 2^(12t_p)−1. Each of the five target residues for q above costs at most one class of j modulo t_p (or has no solution). Thus for p≤X its total number of appearances in 1≤j≤X is at most 5(X/t_p+1). After dividing by X and weighting by 1/p, the series with t_p in the denominator is summable (the elementary prime-count upper bound suffices), and the extra 1/X term is bounded. The number of prime divisors p>X of the five-term product at any j≤X is O(X/log X), since that product has logarithm O(X). Their reciprocal mass is O(1/log X), uniformly. The local formula then proves the claimed bounded mean.

The [cross-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) keeps the physical interior mark. The partner archive's [knight overlap](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md), [Pell–zeta capacity](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/05-knowledge/results/pell_zeta_scale_20261011.md) and [Walsh cycle support](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/01-canon/theorems/THM-081-walsh-cycle-formula.md) suggest, respectively, holding the marked site fixed, keeping the normalized multiplicative weights, and distinguishing a joint exceptional packet from average marginals. The rate is about locally expected prime counts, not actual occurrences of the thirteen-prime tuple or a leading-column result.
