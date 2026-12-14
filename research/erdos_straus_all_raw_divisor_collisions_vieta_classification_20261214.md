# Every raw Type II divisor collision lies on a uniquely seeded Vieta orbit

[Cauchy's divisor reformulation and Pell example](https://github.com/eliottcassidy2000/math/blob/c9c8327df8b1542a99493fe5bc7ccd95e2b54574/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md) give double fibers and a nonshortcut family. Here is a classification **before** the prefix-eligibility filter. For m≥4, D=mY−1, if x<z are divisors of Y² equal modulo D, then
```
z−x = D gcd(x,z).
```
Moreover the full list of such pairs is given by the recurrence below. Congruence eligibility and primality are separate filters.

## Reduction and the signed descent

Write x=hu, z=hv with h=gcd(x,z). Since gcd(h,D)=1, v−u=kD for k≥1. Since lcm(x,z)=huv divides Y², write Y²=Auv where h|A. The equation is the negative-sign instance of
```
Y² = A u (u+k mY+eps k),   eps ∈ {−1,+1}.
```
Allow either sign during descent. For eps=−1, no integral positive solution has u<k: as a polynomial in Y, the left-minus-right is Y²−AkmuY+Au(k−u). It is positive at zero and negative at one, so one of its roots is strictly between zero and one. Its integer root sum excludes any integer root. If u=k on the negative side, the positive root is Y=Amk².

Otherwise set Y'=Y−Akm u. The identity Y Y'=A u(u+eps k) shows 0<Y'<Y. Then u'=u−kmY'+eps k is a positive integer, because Y'²=A u u'. Rearranging shows (Y',u',−eps) satisfies the opposite-sign equation. In particular u'≡u mod k. Repeating until Y cannot descend reaches the negative seed u=k, Y=Amk². Therefore k divides every u in the chain, hence also v; coprimality forces k=1. This is the marked-variable descent from the [cubic cutoff atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/bedad6c1b624f8a43f83244b090f57ef4663ef07/abstract-concepts/vieta-base-jump-adjacent-triangular-pair.md), but this time the sign must travel with the state.

## Exact generator and first nonshortcut

For each A≥1 start at (u,Y,eps)=(1,Am,−1). One upward step is
```
u_new = u+mY+eps;
Y_new = Y+Am u_new;
eps_new = −eps.
```
At every negative-sign state, take v=u+mY−1 and output (hu,hv) for all h|A. These are exactly the raw collisions. For sufficiency the upward step inverts descent, so Y²=Auv. The gcd of the normalized pair is preserved: on descent v=u+mY+eps≡u−mY'+eps=u' with the sign of the mY term reversed only if switching to a signed difference. More directly,
```
gcd(u, u+mY+eps) = gcd(u,mY'+eps),
gcd(u,u')       = gcd(u,mY'−eps).
```
To verify coprimality without conflating these two expressions, use the seed and the equation modulo any common prime of u and v. Such a prime divides Y (as both u and v do) and would then divide eps, which is impossible. Thus h is the actual gcd at every negative state. The seed gives exactly the shortcut pairs (h,mYh) with h|Y/m. For n=Am² the first later negative state is
```
u=(n+1)², Y=Am(n+1)(n+2), v=n(n+2)² .
```
This recovers the archived example m=4,A=5: Y=132840, u=6561 and v=537920. It is a closed formula for every m,A, with no requirement that D is prime. The affine recurrence gives the relevant branch directly, rather than searching the intermediate solutions of a generalized Pell equation (compare [the standard norm-equation framework](https://math.stanford.edu/~conrad/154Page/handouts/genpell.pdf)).

## Sparsity before the prime filter

For fixed m, the first later state contributes exactly tau(A) pairs for every A with Am(Am²+1)(Am²+2)≤X. The largest such A is (X/m⁵)^(1/3)+O_m(1). Subsequent negative states have Y≥Am(Am²)^(2j), j≥2, since each upward step multiplies Y by at least Am². Thus later states altogether contribute O_m(X^(1/5) log² X), by summing tau(A) up to O_m(X^(1/5)) and allowing O_m(log X) steps. The elementary divisor sum gives
```
number of nonshortcut raw collision pairs through Y=X
  ~ X^(1/3) log X / (3 m^(5/3)).
```
A collision contributes to the conditional prime-row density only if its common class passes the prefix constraint d≡−Y mod gcd(D,L). The count above does not estimate how often the generated D is prime or forceable.

[Exact replay](./erdos_straus_all_raw_divisor_collisions_vieta_replay_20261214.js): 108,000 (m,Y) cases (4≤m≤12, Y≤12000), 116,714 raw collision pairs, five nonshortcuts. Every raw pair matched the generator and no extra pair was generated.
