# Exact multiscale fold: gcd components, conditional chain, and no repeated slow-factor charge

Extends [Klein's mixed-scale gcd factorization](https://github.com/eliottcassidy2000/each-problem/commit/79e1e5b3b81a8da703d18f98a92cda9957d8592a) and [the common-cell fractional capacity bound](https://github.com/eliottcassidy2000/each-problem/commit/ea7f751edb68ce830796b0d1aef915e3ca9636ae). The point is to retain the next slow block without pretending separate projected fibers are independent.

Let A be the unscaled slow live set (it may itself be an intersection of several slow blocks); B_i are fast live sets, scaled by integers c_i. Define E=A∩intersection_i {t:c_i t in B_i mod1}. For added fold at speed v write
    g_i=gcd(v,c_i),  p_i=v/g_i,  s_i=c_i/g_i,
    P=lcm_i p_i,    g=v/P=gcd(v,c_1,...,c_k).
Let F_v be the normalized v-fold. Grouping j=r+P*l gives the exact identity, pointwise away from boundaries:
    F_v(E)(x)=1/P sum_(r=0)^(P-1)
      F_g(A)((x+r)/P) * product_i 1_(B_i)({s_i(x+r)/p_i}).
Indeed all fast factors are constant on that fiber, since c_i*P/v=c_i/g is integral. The combined slow block is folded *once* and retained as a joint mark. In particular one must not multiply slow marginals first.

## Exact factorization across connected components of the denominator-overlap graph

Join i,j iff gcd(p_i,p_j)>1. Let C range over its connected components, P_C=lcm_(i in C) p_i. These component moduli are pairwise coprime. Define the actual component profile
    G_C(x)=1/P_C sum_(r=0)^(P_C-1) product_(i in C) 1_(B_i)({s_i(x+r)/p_i}).
If g times every interval length of A is integral, its fold is alpha=|A|, and the Chinese remainder theorem gives
    F_v(E)(x)=alpha * product_C G_C(x).
This is exact for fixed x, not independence of the component profiles as x varies. In general, if A is a union of R_A disjoint intervals,
    (alpha-R_A/g) product_C G_C(x) <= F_v(E)(x)
      <= (alpha+R_A/g) product_C G_C(x).
The slow discrepancy is incurred only once. A connected denominator component cannot be split by this argument; it requires its actual joint fiber.

When every p_i is pairwise coprime, G_{i}=F_(p_i)(B_i)(s_i x), recovering the single-scale quotient formula for each component simultaneously. In that special regime, if p_i>R_i/|B_i| for each fast block and g>R_A/alpha, every profile has strictly positive uniform lower bound
    (alpha-R_A/g) product_i (|B_i|-R_i/p_i).
Thus all phases of the added runner have positive surviving mass, and the bound is structural rather than an absolute height band. It is a sufficient restricted test, not an assertion about all cores.

## A nested exact reduction for arbitrary overlapping denominators

Inside an unresolved connected component, do not restart from independently folded marginals. Keep a partial weighted function indexed by the remaining residue. Sort the denominators in any chosen order and let P_i=lcm(p_1,...,p_i), P_0=1. Initialize H_k(r)=F_g(A)((x+r)/P_k) if keeping the whole joint block (or H_k=1 for a pure component). From i=k down to1, compute
    H_(i-1)(r)=1/(P_i/P_(i-1)) sum_(h=0)^(P_i/P_(i-1)-1)
      H_i(r+h P_(i-1)) * 1_(B_i)({s_i(x+r+h P_(i-1))/p_i}).
The final scalar H_0(0) equals the literal fold: by construction each deferred factor i depends only on r modulo its own p_i, which divides P_i. At each descent it is integrated exactly once over the new fiber; earlier factors are constant on that fiber. This is a tower of conditional expectations, not independent multiplication. For a fast component use P_k=P_C and initial H_k=1. It is also valid when a new block has p_i dividing the old P_(i-1); then the new factor is a pointwise update with no extra summation.

## Exact controls

For the speed-one slow interval and three fast cores [1,2],[1,3],[2,3], compared 9,600 literal v-fiber counts with the grouped count for v<=60 at rational phases 1/101,21/101,51/101,91/101 and the scale grid c1=2,5,8,11,14; c2=3,7,11,15; c3=4,8,12,16. Separately scale v and all three c_i by14, using v/14 in {6,10,12,15,18,20,30,42,60}, c1/14 in {2,3,5,6,10,15}, c2/14 in {3,4,6,10,15}, c3/14 in {2,5,7,10,15}. At the same four phases, all 5,400 aligned literal fibers equal the exact connected-component product, including 320 fully split and 1,028 two-component cases. These integer checks retain every named factor inside a component.

Archive bridges: [capped envelope](https://github.com/eliottcassidy2000/math/commit/d0fada1ff14eb05e8564a4580293eec36e47c9cd) gives fixed-core estimates only; [dilation blindness](https://github.com/eliottcassidy2000/math/commit/f34eac0faf617b6a8c1f4e0730ef4cb2600db671) explains why absolute height should be factored out; [prime-exponent register](https://github.com/eliottcassidy2000/math/commit/cd2be2de34ac23d8435848b09ad6ff0871e46eb0) suggests retaining exactly the common prime supports. [Normalized trace versus wild adjoint](https://github.com/eliottcassidy2000/absolute-shtuka/commit/37431f491f4765f5d35dc4ae0ce458604ba90bc7) is an analogy of a normalized projection, not an identification with this real-circle conditional average. No unrestricted LRC claim.
