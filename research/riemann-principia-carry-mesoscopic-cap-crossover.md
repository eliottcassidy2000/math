# A mesoscopic carry law when the cap slack nearly reaches the carry scale

This extends the [varying-cap cubic law](https://github.com/eliottcassidy2000/math/blob/616261d57b8fa19916bbd9eb4d861da146b889d1/research/principia-marked-carry-length-varying-cap-leading-law.md) across the regime where its cubic coefficient vanishes. Set q=81/64, b=17^r, and digit cap D=17b+E_r with integer E_r≥65 and E_r=o(b). Define ℓ_r=log_q(b/E_r); then ℓ_r→∞, but ℓ_r/r may tend to zero. In the unrestricted model with endpoint b and r marked zero digits,
```
L_min(r) ~ (4/π²) r² ℓ_r.
```
In particular E_r=floor(17^r/r^a) for fixed a>0 gives L_min(r)~[4a/(π² ln q)]r² ln r. Reports of vanishing cubic cost do not distinguish such caps.

## Lower bound without assuming the length is cubic

For any carry word, terminal zero forces y_j≤D/17 by backward induction. With z_j=D/17−y_j≥0, exact telescoping gives Σ_(j<k) q^(−j)(D−e_j)≤81E_r/17. Up to k=floor ℓ_r the total undiscounted deficit is O(b)=O(D). Suppose a short word of length ≤(4/π²−ε)r²ℓ_r exists along a subsequence, for fixed ε between 0 and 4/π². Pad its far end by zero digits and carries to length floor((4/π²−ε)r²ℓ_r). The weighted value and all vanishing Hasse marks remain unchanged in the reverse carry convention. This also ensures L/r²→∞, without using the original cubic lower bound.

On this grid the [first-root Chebyshev test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) reaches its exact half-mass cut before (1−c_ε)ℓ_r sites. Its supremum and variation are bounded, and it is uniformly positive in a fixed right-hand scaled neighborhood of its first root. Moving the cut a sufficiently small fixed fraction of ℓ_r sites to the right therefore adds Ω_ε(ℓ_r) to the signed test sum, while staying inside the forced prefix. Grid error and total normalized deficit are both O(1), so this contradicts vanishing of the marks.

## Upper bound with a fixed-width smoothing bank

Use the greedy integer ramp y_(j+1)=max(0,ceil((81y_j−D)/64)). Before clamping d_j=b−y_j follows
```
q d_j + E_r/64−1 ≤ d_(j+1) ≤ q d_j + E_r/64 .
```
Since E_r≥65, E_r/64−1≥E_r/(64·65). Thus the first zero occurs at s=ℓ_r+O(1), and Σ_(j<s)d_j=O(b) by geometric growth. The exact Taylor target still depends on b and r, not E_r, so the tail's required jet remains integral.

Take any fixed C>4/π² and N=ceil(C r²ℓ_r). Then s/N lies below a fixed fractional dilation of the first Chebyshev U_r root. The [strict continuous sign-profile support inequality](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md), with a fixed dilation width chosen using C, yields an r-independent slack δ>0. In normalized tests with integral |p|=1 the grid, exterior geometric and weighted-prefix errors are all O(r²/N)=O(1/ℓ_r), using the supremum and variation bounds in that proof. Use a **fixed** smoothing width w large enough that (1−δ/2)(17+128/w)<17. Smoothing's adjoint costs O(wr²/N)=o(1), so the full moment target is inside the smoothed support body for large r. The existing exact quotient rounding changes any digit by O(2^r)=o(b), fitting the fixed digit slack. The same proof would not directly work with a prechosen width √r when ℓ_r grows very slowly. Thus limsup L_min/(r²ℓ_r)≤C for every such C.

This settles the mesoscopic regime ℓ_r→∞. It says nothing when E_r/b remains bounded away from zero (ℓ_r stays bounded), and does not address the pinned phase.
