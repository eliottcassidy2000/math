# The exact mass of the rounded tangent window across the slow-correction crossover

This refines the [slow-perturbation result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/53ffbcd6f311ff443853fd1a943837a99ebe5b6e/sources/hardy-project03-critical-tangent-slow-perturbations.md) and recovers the unperturbed [critical rounding law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d8b29f0680be98f56ece43456d9c1ba25c3a1f0c/sources/project03-tangent-critical-offset-mass-rounding-law.md). The underlying source reduction is the [one-sided tangent window](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d37315e98e9afe3a2efd2661c13d96ca81e94c4a/sources/heraclitus-project03-order-six-exact-tangent-window.md). We are measuring successful offsets for a fixed good step, not deciding the specific Lean rotation.

Let q run through primitive convergent denominators for an irrational rotation alpha. Reflect the phase orientation so that the relevant principal increment of q is -e, e=||q alpha||, and use the positive phase window (0,h(n)). Put
`
c=q e -> 0,   b=sqrt(c),   T=q/b,   a=sqrt(tau)>0,
L=floor(2a/b),   f={2a/b},   delta=max(b,T^(-theta)).
`
Assume n h(n)=tau+kappa n^(-theta)+o(n^(-theta)), theta>0, uniformly in the ordinary tail sense. Restrict to starts beyond a fixed point where 0<h(n)<1/4. Let M(q) be the Lebesgue measure of offsets beta admitting at least one accepted progression of length L and step q. Define
`
D=(1+f)b + kappa T^(-theta)/a^(1+theta).
`
Then the unified formula, not just an order-of-magnitude bound, is
`
M(q) = b * integral_0^1 (D-b x)_+ dx + o(b delta).
`
If D<=-eta delta along a subsequence for fixed eta>0, the accepted set there is eventually empty. The formula alone makes no emptiness claim when D=o(delta).

## Three regimes

- **Slow correction dominates**, T^(-theta)/b -> infinity. For kappa>0 the measure is asymptotic to **kappa tau^(-(1+theta)/2) q/T^(1+theta)**. For kappa<0 there are eventually no successful offsets. This supplies the missing exact coefficient in the positive case.
- **Comparable correction**, T^(-theta)/b stays bounded. Write H=1+f+kappa(T^(-theta)/b)/tau^((1+theta)/2) (it need not converge). Then M(q)=c F(H)+o(c), where **F(H)=0 for H<=0; H^2/2 for 0<=H<=1; H-1/2 for H>=1**. In the middle regime only a fraction H+o(1) of the q available launch residues can have positive-length offset intervals when H is bounded away from 0 and 1. The perturbation shifts the rounding cutoff, and clipping the surviving fractions is what gives the quadratic part.
- **Faster correction**, T^(-theta)/b ->0. The coefficient of c is 1/2+f+o(1), as in the unperturbed rounding law. In particular the O(1/n) correction to n h(n) in the exact tangent formula is faster: T^(-1)/b=1/q.

## Proof: a uniform arc sandwich

On a successful run at n+jq write the positive signed phase as y+(L-1-j)e with y>0. There is no wrap, since all phases lie in one quarter arc and consecutive differences have the same small signed value. Write u=n/T, w=T y, x=j b and ell=1+f, so (L-1)b=2a-ell b. The condition becomes
`
(u+x)(2a-ell b-x+w)
 < tau + kappa T^(-theta)(u+x)^(-theta) + o(T^(-theta)(u+x)^(-theta)).
`
At the grid point x closest to a the unperturbed product is tau+O(b). The right side is tau+O(T^(-theta)) there, uniformly even if u is large, since u+x is bounded below. The nonnegative contributions linear in u and w give u,w=O(delta) for every accepted run: the coefficient 2a-ell b-x is bounded below and the coefficient of w is at least x. Evaluating again at this grid point and expanding implies
`
u+w <= D+o(delta),
`
uniformly. Here the rounding error in the quadratic at the nearest point is O(b^2), hence o(delta).

For the converse it suffices to take the first launch in the residue r, i.e. n=r, for eta q<=r<q, where eta>0 is fixed. Then n tends to infinity uniformly and u=r/T=O(b). Take w>0 with u+w < D-eta' delta for any fixed eta'>0; if no such positive w exists the corresponding inner interval is empty. To see the entire run works, the unperturbed product is tau-(x-a)^2. Away from a fixed small neighborhood of a this has a fixed gap, and the correction to n h(n) is o(1) uniformly since n>=eta q. Inside that neighborhood the first-order perturbation of the left-minus-right difference is
`
a(u+w-D) + O(|x-a| delta) + o(delta).
`
Choose the neighborhood small relative to eta', then take q large. The negative margin dominates there. This proves the inner inclusion without any monotonicity or derivative assumption on h beyond the stated asymptotic.

For a general launch n=r+kq with 0<=r<q, the final phase center is the center for r shifted by -ke. Thus beta is measured in a negative arc from that base center, with scaled offset z=T(ke+y)=kb+w. The bound on u+w becomes
`
0< z <= D - b (r/q) + o(delta).
`
Taking the permitted first launch k=0 supplies the matching subinterval, except for r<eta q. There are q base centers, within O(e) of a regular grid after a common translation, by the reduced convergent P/q. The arcs have length O(delta/T) = o(1/q), so they are disjoint for large q. Summing their lengths sandwiches M(q) between the associated Riemann sums. The missing eta fraction contributes O(eta b delta); the eta' margin loses O(eta' b delta). Send both arbitrarily small. Since b=q/T, this proves the formula. The same upper inclusion proves emptiness under a strictly negative limiting margin.

The calculation does not supply positive intervals at a particular algebraic phase, certify infinitely many strict negatives for the original recurrence, or reconstruct an absolute shtuka.
