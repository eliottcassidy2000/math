# One full-octave Möbius read on the curved twin-root support

This combines [the curved named-root frontier](https://github.com/eliottcassidy2000/math/commit/1bbfd42e22bc804a1658957e83015b091bda8d01) with [Parmenides's full-octave quotient-Möbius read](https://github.com/eliottcassidy2000/abstract-structures/commit/ecc9e6797ffdec14b12ac8d7f6e66fd49225ff54). The curves do not require new endpoint reads if we pass to smoothly weighted roots and keep Möbius on the quotient. Under Dirichlet GRH one sufficient remaining estimate is a single signed, full-octave weighted read per modulus, summed absolutely with total o(X/log² X). Neither it nor the twin conjecture is proved here.

## Precise reader

Fix sufficiently small s>0, and let χ be smooth with values in [0,1], equal to 1 for z≤1 and 0 for z≥2. For odd q=uv, (u,v)=1, define m=min(u,v) and M=max(u,v). Start with the fixed rectangle M≤X^(1/2+s) and the fixed complementary-product cutoff q≤2L, L=X^(37/38+s). If convenient take s smaller than any desired final support slack. With
```
B(u,v) = Π_(w=u,v) (1−χ(q^14 w^5 / X^(16+s))),
D(u,v) = Π_(w=u,v) (1−χ(q^6 w^15 / X^(13+s))),
W(u,v) = (1−B(u,v))(1−D(u,v)),
```
put
```
F_q(X) = Σ_(u v=q, gcd(u,v)=1, M≤X^(1/2+s))
              W(u,v) Σ_(X<n≤2X, n odd, u|n, v|n+2) μ(n/u) μ((n+2)/v).
```
The sum has one signed scalar per modulus and no maximal endpoint. For each q, roots with W nonzero satisfy q^14 m^5 <2X^(16+s) and q^6 m^15<2X^(13+s). The sufficient open input is
```
Σ_(q≤2L, q odd) |F_q(X)| = o(X/log² X).
```
The two factors are still named inside the gate. No claim is made that an all-roots sum without that gate controls this weighted sum.

## Why the cut stays independent of time

Start with the Parmenides/Erdős exact complementary filter χ(q/L) and the fixed short-factor rectangle. Only the residual sum changes. To compare it to the version with W, it is enough to discard successively B and (1−B)D. Work back in the original divisor box a=n/u,b=(n+2)/v. The support of B forces q^14 m^5≥X^(16+s), a strict power saving for the first inverse scale; the other Bettin–Chandee scale then saves automatically. The support of D forces q^6 m^15≥X^(13+s), a strict saving for Dong–Robles–Zeindler and fits the numerator condition. The original paired inverse bounds are uniform for all endpoints and every subrectangle of the dyadic divisor box. Exact dyadic overlap uses a fixed factor loss, absorbed by s. In particular, take X sufficiently large that *any* box touching either saving region satisfies that estimate with half its original exponent margin, whether or not B or D is identically zero elsewhere in the box.

Here is the weight-transfer detail. In coordinates a,b,n the two complements are n/a and (n+2)/b. Each smooth cutoff has an argument which is a monomial in n,n+2,a,b times a constant power of X, so each mixed derivative with respect to the scaled coordinates a/A,b/B,n/X (up to one derivative per coordinate) is O(1) on the box. Where a χ factor has nonzero derivatives its argument belongs to [1,2]; elsewhere it is constant. This also holds for χ(q/L). Thus ordinary three-variable Abel summation gives only a constant weight-variation charge when using the signed box discrepancy uniformly in the three interval endpoints. If the rectangular caps are in use, smooth them at fixed factors around X^(1/2+s) first. The difference from the hard caps is supported where an original divisor is ≤O(X^(1/2−s)), already allowed in the uniform thin-shore argument; alternatively leave their effect as the original uniform thin-shore endpoint deletion. With smooth caps in the reader the support constant is at most 2, which is absorbed in exponent slack. Hard rectangle cutoffs can therefore be replaced by smooth cap weights on both named factors in the displayed sufficient input. The continuous term is negligible by the same boxwise longest-variable unshifted Möbius bound with the smooth weight and arbitrary log margins. Restoring log² q costs only log² X, so all discarded terms are o(X). The remaining exact contribution is the sum of χ(q/L) log² q F_q(X), proving the implication with no square-divisor multiplicity.

## Scope

For plain unweighted root sums on a *sharp* curved support, the smooth transfer above makes no claim. The point is that root weights are fixed for the whole octave, allow cancellation across eligible roots, and each depends only on the two factors identified by the residue. This also bypasses the many squareful-gate choices: μ(n/u)μ((n+2)/v) includes the exact quotient-squarefree conditions. The earlier [Wythoff strip shifts](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94), [Neményi pressure chart](https://github.com/eliottcassidy2000/math/commit/5e4f707b819e82cb270ed143934d8f1a1f33c2e1), and [Golay bank comparison](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c) all distinguish fixing a bank at the beginning from varying the probe during transport.
