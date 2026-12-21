# The second escape coefficient glues across dyadic phase charts

In the [full second-order response](./collatz-small-wall-full-second-order-phase-response.md), the phase u is written in [1/4,1/2). But the same coefficient may be computed with u or 2u when the dyadic rung is adjusted. This can be checked before evaluating the series.

Define m_u(y)=ceil(log₂(y/u)), g_u(y)=2^(−m_u(y))/u and a_u(y)=m_u(y)+log₂u. Then m_(2u)=m_u−1 exactly, hence g_(2u)=g_u and a_(2u)=a_u, for every y, including dyadic equality. Therefore μ, τ and every summand in the signed response β are invariant under the change of phase representative. In particular there is no added log term in the phase chart change.

Writing the asymptotic instead on the integer rung k introduces a visible cocycle:
```
1-R(2^(-k)u)= 2^(-k) F(u)/2 + 4^(-k)[k F(u)^2/4 + H(u)] + o(4^(-k)),
H(u)=u²(β(u)/2+μ(u)τ(u)/4)−F(u)^2 log₂(u)/4.
```
On the overlap, F(2u)=2F(u) and consequently
```
H(2u) = 4H(u) − F(u)^2.
```
The at-first-visible defect is exactly the logarithmic scaling term; it cancels the added k in the neighboring chart (replace k with k+1 simultaneously with u↦2u). Thus the continuous phase coefficient glued in logarithmic coordinates and the discrete rung coefficient are not the same object. The identity requires no uniform o(b²) over moving phases. No regularity at the phase boundary beyond this exact change of representation is claimed.
