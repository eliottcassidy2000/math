# Rank-two Frobenius towers at arbitrary stride

2026-12-11. The absolute-stride minimum-rank result and Euler's joint-stability refinement suggest asking for the exact rank-two gate **without** imposing stability under q-Frobenius. It has a full answer, including the base-change branch.

Let q=p^k, E=F_(q^m), m>=3. Let F be absolute Frobenius and let e>=1 be the stride. Set g=gcd(e,km), d=gcd(g,k), b=p^d, t=g/d, r=m/t, L=k/d. The exact rank-two gate for a chart W=span_(F_q)(1,u) with u of degree m and W stable under F^e is

    r divides b-1, or r=p.                                   (1)

This is exact for full-degree points at every q, including r=1. For sufficiently large q, uniformly for fixed m and any fixed dilation h, it holds also for projective generators or hth powers of projective generators. The resulting line gives a B_(m-1) set carrying 0,h,h p^e,h p^(2e),... modulo (q^m-1)/(q-1); finite prescribed truncations become ordinary integer marks.

## Necessity

Put G=F^g and T=F^k. Stability under F^e is the same as under G. Here gcd(t,L)=1 and G^L=T^t. On W the semilinear G fixes 1, and induces a semilinear bijection on the quotient line W/F_q. The linear map G^L induces a multiplier lambda in F_q whose commute relation with G forces lambda in F_b. It has the two eigenvalues 1 and lambda. If lambda differs from 1 its order is ord(lambda)|b-1. If lambda=1 the matrix is identity or a nontrivial unipotent of order p. But T^t has order exactly r on a full-degree point, hence also on W. This gives (1).

## Sufficiency: choose the missing degree in the fixed field

If r=1, the field B=F_(p^g)=F_(b^t) contains an element of degree t=m over F_b, which has the same degree over F_q by gcd(t,L)=1. The span of it and 1 is stable under G.

If r>1 divides b-1, choose lambda in F_b^* of order r and c in F_q^* of norm lambda to F_b. Then N_(E/B)(c)=lambda^r=1. Hilbert 90 gives nonzero solutions of G(u)=cu, and all solutions form u_0 B for one nonzero u_0. Every nonzero solution satisfies T^t(u)=lambda u.

If r=p, instead choose c in F_q with Tr_(F_q/F_b)(c)=1. Then Tr_(E/B)c=p=0. Additive Hilbert 90 (or the kernel/image dimension of G-1) gives the affine solution space u_0+B to G(u)-u=c, and each solution satisfies T^t(u)=u+1. These two constructions make span(1,u) stable.

It remains to ensure full degree; the T^t period alone can overlook some prime factors of t. For each prime ell|m, the corresponding maximal proper subfield is H_ell=F_(q^(m/ell)). If ell|r, a point of exact T^t-period r is not in H_ell: restricting to it removes at least one ell from that period. If ell does not divide r, then ell|t and B intersection H_ell has size b^(t/ell). In the additive construction this bounds the intersection of the affine solution set by b^(t/ell). In the multiplicative construction the same holds because the ratio of two nonzero solutions in H_ell belongs to B intersection H_ell, and zero is already included. Thus the fraction of solutions excluded for these primes is at most sum_(ell|t) b^(-t+t/ell)<1; for t>=2 it is bounded by omega(t)2^(-t/2)<1, with t=1 having no further primes. When no such exclusions occur in the multiplicative case choose any nonzero solution. A full-degree point exists in all cases.

On the resulting line take a full-degree direction theta; the affine points theta+F_q are on it. Katz's [line character-sum estimate](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf) and the divisor character sieve from the [hyperplane census](kaczynski_singer_frobenius_fixed_hyperplanes_and_cubic_stride_20261211.md) give projective primitivity (or fixed dilation) for large q. Stability preserves the marked powers. The [B_(m-1) proof](kaczynski_singer_frobenius_tower_minimum_rank_and_projective_bh_20261211.md) uses equality, up to a scalar, of two monic products of degree below m.

When t=1, (1) reduces to the joint-stability rank-two gate. When t>1, the difference is genuine: binary m=6, k coprime to 3, stride e=3 has t=3 and r=2, hence a projective B_5 tower in the wild branch, although the q-Frobenius-stable rank-two version cannot exist in this characteristic for that stride and odd k. The arithmetic action on the missing degrees of t is supplied by the choice of solution, not by extra eigenvalues.
