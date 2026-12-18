# Every first-overrun pin obstruction is a subfield subline

This extends the [periodic-mask norm-distance and pinning theorem](https://github.com/eliottcassidy2000/math/blob/e9a9663b4af21831126f087170b3e08b71c44c7c/research/witt-periodic-hasse-fiber-norm-distance-and-root-pins.md), the [four-pin case](https://github.com/eliottcassidy2000/math/blob/9ef4079a4db3e7c080c5065349377e024d01fa6e/research/ramanujan-witt-two-block-four-pins-inversive-plane.md), and complements the [affine subfield ranks](https://github.com/eliottcassidy2000/math/blob/bfdbb25160731d023ee16bdd445175b33aa0af69/research/witt-hasse-masks-exact-affine-subfield-rank.md).

Let q=Q^t, t>=2, and take products of t independent degree-at-most-a homogeneous binary forms, evaluated on the t Frobenius conjugates of a named projective point over F_q. Work with their F_q-linear span and choose any nonzero representative at every site. Assume a>=1. Put N=ta+2, and take N distinct sites when available. **Their evaluation rank drops iff they lie on one PGL_2(F_q)-image of P^1(F_Q); the rank is exactly N-1 in that case.** In particular, if Q>=ta+2, arbitrary pinning is possible on N sites as well, though some N-site sets fail. In the periodic Hasse model a=p^r−1. The statement restricts to the original affine named sites.

Proof:
1. Any <=ta+1 sites are independent: to isolate any one, assign each other site to one of the t Frobenius factors with capacity a. Put its linear zero in that factor. Fill unused slots with a linear form nonzero at the target. This proves every dependence on N sites has all coefficients nonzero.
2. Fix two sites i,j and split the ta others into t packets of a sites. Their product of linear zero factors vanishes at every site except i,j. A dependence therefore fixes the ratio of its two nonzero evaluations, regardless of the split.
3. Put any two other sites x,y in packets 0,1 and exchange them; all other sites and factors are unchanged. The quotient of the old and new ratios is C^(1-Q), up to inversion, where C is the cross ratio of i,j,x,y computed by determinants. Hence C is in F_Q. Fix x and vary y; the unique chart sending i,j,x to infinity, zero, one sends every point to P^1(F_Q).
4. Conversely the form space transforms under projective change of coordinates, with independently conjugated changes in its t factors. After taking the sites into F_Q, representatives may be chosen in F_Q, so the product evaluates as an ordinary form of homogeneous degree ta. Thus rank is at most ta+1; step 1 forces equality. Representatives differ by nonzero coordinate scalars and do not change rank.

For N<=Q+1 the number of failing projective N-sets is
binom(q+1,3)/binom(Q+1,3) * binom(Q+1,N).
Each triple determines its unique subline; count triples to get the number of sublines. In the affine chart, let T be the subline count above and U=binom(q,2)/binom(Q,2) the number of sublines through infinity. The count is (T-U)binom(Q+1,N)+U binom(Q,N).

Exact F16 replay, Q=4, t=2, a=1: the matrix with columns 1,x,x^4,x^5 on all 1820 affine quadruples has 260 rank-three sets, each and only when the cross ratio is fixed by the fourth-power map. At Q=9,t=2,a=2, the same proof classifies every six-site failure (including nonaffine sublines).

More generally products may have unequal positive capacities and conjugation powers p^e for an active set of at least two indices e. Pair exchanges force the cross ratios to lie in the field of size p^g where g=gcd(f,{e-e0}), q=p^f. Conversely on that subline all active conjugate coordinates agree up to the common field automorphism p^e0. Replace ta by the sum of capacities throughout.

This is a named finite-layer interpolation theorem. It does not provide a global comparison lattice or cross-prime height bound.
