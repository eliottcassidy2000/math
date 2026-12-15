# Quadratic entanglement of nested binomial root gates has arbitrary interaction order

This extends [Euler's maximal-Kummer joint law](https://github.com/eliottcassidy2000/math/blob/ccdd753c463138402094f7ec62d40c71a355276a/research/roth-nested-binomial-root-gates-joint-affine-law.md). It specializes the quadratic character correction in [Lenstra–Moree–Stevenhagen](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/character-sums-for-primitive-root-densities/06BB096FE8720E8D604ABD262F827CE6) to finite root-count observables. The densities here are unconditional finite Chebotarev densities, not Artin primitive-root densities, and are not distributions along the primes selected by Roth's proof.

## The entire nonmaximal affine group for a primitive positive radicand

Take b>0 rational and not a proper rational power, degrees d_i, D=lcm(d_i), and f=disc(Q(sqrt(b)))>1. The splitting field at D is the full affine group except when 2|D and f|D. In that case the Frobenius pairs are exactly
    u in (Z/D)^*, v in Z/D, (-1)^v=chi_f(u).
Indeed set alpha=b^(1/D) positive, K=Q(zeta_D). The translation subgroup is e Z/D for e|D; its fixed field inside the full splitting field is K, so alpha^(D/e)=b^(1/e) lies in K. The positive root b^(1/e) has degree e: if its degree is n, the absolute norm is b^(n/e), which is rational only if e|n since the gcd of all prime valuations of b is one. Its real field cannot be normal for e>2 because the other complex roots are conjugate. As a subfield of the abelian K it must be normal, so e is 1 or 2. Quadratic containment occurs iff the conductor f divides D. When e=2, restrict the affine action to sqrt(b) to obtain the displayed sign law. Every pair with that sign occurs by the group order. The argument uses the usual quadratic conductor characterization.

## Lane law, moments, covariance

For a fixed u set g_i=gcd(d_i,u-1); gate i is active iff g_i divides v and then has R_i=g_i unit roots. For any subset J, G=lcm(g_i:i in J). Its simultaneous activation has probability 1/G in the full case and when G is odd. In the entangled case with G even, the probability is (1+chi_f(u))/G. This follows by intersecting multiples of G with the prescribed parity. Inclusion–exclusion gives every state law, and multiplying by products of powers of the g_i gives all mixed moments. As before, a gate with R_i>0 reports at degree p-1-R_i at sufficiently large good primes.

Every marginal mean is 1 (irreducibility, by the same norm argument). Write n=gcd(d,e). Then
    Cov(R_d,R_e)=tau(n)-1 + 1_(at least one degree even and f|n) tau(n/f)
in the entangled case, and omit the last term in the full case. Indeed for the pair the maximal-case conditional expectation is gcd(n,u-1). The extra term is zero if both degrees are odd, else the average of chi_f(u) gcd(n,u-1). Expand the gcd as sum_{a|n,a|u-1} phi(a). The sum of chi_f on the kernel of reduction to units mod a is zero unless f divides a, when its normalized average over that kernel is 1. Each divisor a divisible by f thus adds exactly one. In particular covariance can be zero although the full report law is coupled.

## Arbitrarily large first visible dependence; exact least polynomial degree

Choose k distinct odd primes q_i=1 mod 4, let b=product q_i and take degrees (2,q_1,...,q_k). Now f=b and the single Galois relation is (-1)^v=product chi_(q_i)(u_i), where u_i is u mod q_i. The pairs (u_i,v_i) at the odd ports are independent uniform, because v mod 2 is the uniquely determined CRT coordinate. Writing X_i=R_(q_i) and Y=R_2, one has Y-1=product chi_(q_i)(u_i). Every proper subcollection of (Y,X_1,...,X_k) is independent: either omit Y or leave at least one independent mean-zero character unobserved. The full split event has probability twice the product of the marginals, because all odd gates splitting completely forces every u_i=1, hence Y=2. This holds at arbitrary k, with no extension-field or prime-independence conjecture.

More precisely at a port q:
    E[chi_q | X=0 or q]=1,       E[chi_q | X=1]=-1/(q-2).
Therefore E[Y-1 | X_1,...,X_k] is the product of these one-port scores. Because Y-1 is a sign, the formula specifies its entire conditional distribution. The character sees the distribution of X but not its average:
    E[chi_q X^a]=0 at a=0,1,
    E[chi_q X^a]=(q^(a-1)-1)/(q-1) for a>=1.
For a>=1, average the u=1 lane (where X=q with probability 1/q) and the remaining lanes (where X=1 and their character sum is -1). The conditional-bias formula follows by the same average. Thus every joint polynomial of total degree <2k+1 has the same expectation as in the independent product of marginals. A monomial involving Y can be made linear in Y because Y is 0 or 2 on both laws; after centering that factor, every odd port needs degree at least two. The first difference at degree 2k+1 is exactly
    E[(Y-1) product_i (X_i-1)^2]=1,
where the independent value is zero. This is sharper than just noting vanishing covariance: maintaining every first moment across all ports can hide the entire relation.

At b=5 with degrees (2,5), the only nonzero joint masses for (Y,X) are (0,1): 1/2; (2,0): 1/5; (2,1): 1/4; (2,5): 1/20. Their covariance is zero. The cubic witness gives 1. With b=65 and degrees (2,5,13), every pair of reports is independent but the first polynomial witness has degree five.

## Scope and archive bridges

[Affine fixed-point atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c2fcc160b824f49214ce2fb417824fe026a3954d/abstract-concepts/affine-frobenius-fixed-points-price-root-gate.md), [filtered affine congruence grid](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), [Frobenius seam parity](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/frobenius-seam-parity-obstruction.md), [degree-ten numeral archive](https://github.com/eliottcassidy2000/numerology/blob/main/10/extension-degree-and-hexagonal-routing-deficit.md). The literal transfer is to retain one parity relation on the shared Frobenius carrier that disappears when one marginalizes any necessary port; integral lattice comparison still requires its own lifting and height estimates. Compare [Littlewood's fixed-axis common multiplier](https://github.com/eliottcassidy2000/math/blob/85441534cf47c31815f9a0d524a190f511486785/research/roth_fixed_axis_exact_jet_order_and_cubic_degree_six.md) for the separate issue of budgeting every slope of a fixed input; none of the density assertions pays that budget.
