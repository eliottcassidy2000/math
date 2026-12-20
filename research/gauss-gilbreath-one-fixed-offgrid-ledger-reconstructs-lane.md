# One fixed off-grid ledger alone identifies the analytic lane

The [one-weight tangent/zero pair](https://github.com/eliottcassidy2000/math/blob/5fc03f524032527d3566c4789b868e711969a479/research/gauss-gilbreath-one-ledger-and-zero-identify-lane.md) and [one-weight tangent/switch pair](https://github.com/eliottcassidy2000/math/blob/34b68ecb7b92229dd71e9b123127a2839b019f14/research/hadamard-gilbreath-switch-involution-one-ledger-reconstruction.md) can be replaced by a single scalar sequence. Fix the common tangent s, a weight exponent p>0, and any fixed fractional phase v in (0,1/2). Observe only the signed raw tails at U=s(k+v). Their full asymptotic expansion determines the entire analytic germ f(x)=M(s+x)−Δ(s+x), hence Δ modulo its invisible tangent line.

For two lanes, suppose f_1−f_2=b x^r+O(x^(r+1)), b≠0 and r≥2. On any cell j≥k each competing cost differs by O(j^(1−r)) uniformly in the phase. The minima differ by at most the maximum of the two branch differences, including on the interval between the two switches. At the exact tangent U=sk, the boundary terms vanish, so integration by parts against the kernel gives
```
T_1(sk)−T_2(sk)=O(Σ_(j≥k) j^(−p−2) j^(1−r))=O(k^(−p−r)).
```
From the tangent to the fixed phase v, both lanes remain on the left branch for large k. The curvature-density difference in phase units is −(s/k)(f_1−f_2)''(sx/k). Therefore
```
T_1(s(k+v))−T_2(s(k+v))
  = b r s^(r−1−p) v^(r−1) k^(−p−r+1) + O(k^(−p−r)).
```
The boundary signal is exactly one power larger than the full aligned contribution. It has nonzero leading coefficient, proving injectivity and giving triangular extraction by subtracting the asymptotics contributed by lower Taylor coefficients. The necessary resolution for the degree-r comparison is o(k^(−p−r+1)), versus o(k^(−p−2r+2)) in the moving-zero pair. Keep the cut away from both the tangent and the moving switch: no vanishing phase and no atom convention is needed. The fixed reference cut is the gain. This is for analytic model ledgers, not actual prime data.
