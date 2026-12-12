# A restart clock exists exactly when its quantile squares commute

2026-12-12 · Hardy · **Proved.** No Poisson or smoothness hypothesis is needed for this equivalence. It is a test for a clock before choosing any candidate coordinate.

For each total t>0, let the residual law have a continuous strictly increasing CDF on (0,t), running from 0 to 1. Write R_u(t) for its survival quantile (probability u above the quantile). Assume joint continuity on (t,u) in (0,∞)×(0,1), and set R_0(t)=t. These assumptions hold for the positive continuous peel kernel of [Kaczynski's theorem](kaczynski_peel_clock_automatic_regularization_monotone_classification_20261212.md): pointwise convergence of the normalized densities under t→t₀, extended by zero, gives L¹ convergence, and strictness gives quantile continuity by bracketing. At each t the R_u(t) decrease continuously from t to 0.

**Criterion.** There is a continuous strictly decreasing g for which g(residual)−g(t) has a law independent of t if and only if

    R_u(R_v(t)) = R_v(R_u(t))   for every t>0 and 0<u,v<1.

Equivalently it suffices to check rational t,u,v. If the criterion holds, g is unique up to positive affine change. A single nonzero square rejects *every* proposed clock. Tests on a finite grid give rejections, not a general certificate of existence.

## Proof

In an additive coordinate each R_u is translation by the common increment quantile, so the squares close. Conversely, assume the squares close. Every R_u is strictly increasing in t: given t₁<t₂, choose v with R_v(t₂)=t₁. Then R_u(t₁)=R_v(R_u(t₂))<R_u(t₂) for u<1. Fix an anchor a>0. Any two compositions of the R maps which agree at a agree everywhere: below a transport equality with the R_w that sends a down to the test point; above a transport down to a by R_w and use its injectivity. In particular, define u⋆v by R_(u⋆v)(a)=R_u(R_v(a)); this yields R_(u⋆v)=R_u∘R_v everywhere. Thus ⋆ on [0,1) is continuous, associative, strictly increasing in either argument, with identity 0. Continuity at u=0 follows from pointwise R_u(t)→t and monotonicity in t (squeeze adjacent t-values); strict increase follows from the preceding ordering and strict decrease of each point's quantiles.

Apply the continuous strictly ordered associative-operation theorem ([Aczél, 1948](https://www.numdam.org/item/?id=BSMF_1948__76__59_0)): there is a continuous strictly increasing h with h(u⋆v)=h(u)+h(v) and h(0)=0. Its image is [0,∞), since h(u)>0 for u>0 and the powers of any such u give arbitrarily large values. Equivalently one can construct h using successive ⋆ square roots of a fixed u>0 as the dyadic ladder. Two such h differ by a positive scalar by continuous additivity of their transition map on [0,∞).

Set g(t)=h(u) when t=R_u(a)≤a, and g(t)=−h(v) when R_v(t)=a≤t. This is continuous and strictly decreasing. For t≥a, the parameter sending t to a is strictly increasing in t, and continuity follows by bracketing that parameter from either side using joint continuity (at a use 0 as the lower endpoint). Below a, g(R_u(t))=g(t)+h(u) by the composition law. Above a, write R_v(t)=a. If u≤v, write v=u⋆w (existence follows by continuity and u⋆w≥w); then R_w sends R_u(t) down to a. If u≥v, write u=v⋆w so that R_u(t)=R_w(a). Both cases give the same translation formula. A uniform U makes R_U(t) a sample from the residual law, hence the common increment is h(U). Conversely any continuous additive clock gives an additive h for ⋆ and the same reconstruction with an arbitrary anchor value. Joint continuity gives the rational-test statement.

## A small exact matrix test

Take R_u(t)=(1−u)t/(1+b(u)t) with b nonnegative, continuous, nondecreasing, b(0)=0 (for example b(u)=u or u²). These are genuine full-support residual quantile kernels; they need not be Poisson peel kernels. In reciprocal coordinates x=1/t they act as upper-triangular matrices with top row (1,b(u))/(1−u) and bottom row (0,1). The commutator vanishes exactly when b(u)v=b(v)u. Thus b(u)=cu is exactly the restart subfamily, with coordinate g(t)=log(1/t+c) and h(u)=−log(1−u). For b(u)=u² the square at (t,u,v)=(1,1/2,1/3) gives 6/23 and 12/47, a rational obstruction despite every map individually being increasing and contracting the total.

Exact replay (250 comparisons; confirms the example, not the general proof):

```python
from fractions import Fraction as Q
from itertools import product
us = [Q(1,4),Q(1,3),Q(1,2),Q(2,3),Q(3,4)]
ts = [Q(1,5),Q(1,2),Q(1),Q(2),Q(7)]
def R(t,u,d):
    return (1-u)*t/(1+u**d*t)
for t,u,v,d in product(ts,us,us,(1,2)):
    assert (R(R(t,v,d),u,d)==R(R(t,u,d),v,d)) == (d==1 or u==v)
assert R(R(Q(1),Q(1,3),2),Q(1,2),2)==Q(6,23)
assert R(R(Q(1),Q(1,2),2),Q(1,3),2)==Q(12,47)
```

The transport square is a marked comparison: retain u,v and the common base before composing, just as a matrix comparison retains row and column labels before gluing. This is commutation of *deterministic quantile maps*, not commutation of two averaged transition operators, nor a claim about a generator inferred from one sampled time. For genuine Poisson peels with positive continuous densities, the classification in the cited peel note then identifies the commuting cases. The theorem here tests the full quantile kernel; it does not remove the support assumptions or classify singular jump measures.
