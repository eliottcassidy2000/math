# A sharp right-edge first drop at every Pascal budget

Let M be a power of two, d a power of two with 2d≤M, and k=2d−s with 1≤s≤d. With at most k coefficients and constant coefficient 1, let F(n,k) be the minimum unpunctured subset-zeta output weight on the first n addresses. Put q=M/d. Over every field,

* F(M−l,k)=q for 0≤l<s;
* F(M−s,k)=q−1.

Thus the number of omitted sites required to lose even one full-cube output is precisely the unused coefficient budget up to **the next tier**, not merely the dyadic scale of a missing site. For M=128 and k=13, widths 126–128 still require 16 outputs, while width 125 requires exactly 15. This is a result for the marked Pascal model only.

## No early drop: extend the other side

Instead of extending the coefficients by zero, extend the observed values by zero to the entire M-cube and take the signed Möbius inverse there. Inversion respects the retained prefix, so the full coefficient support is at most k+l and the full output support is exactly the observed one. If l<s then k+l<2d, and the full-cube marked staircase forces q outputs. The full cube has a d-term coordinate-product witness, so q is attainable. For l=s, ordinary zero extension on the coefficient side only gives q−s; to get the last step exactly, use the construction and a lower bound below.

## The critical width: freeze a full zero block and retain its coefficients

Set h to the least power of two at least s and put D=d/h and m=M/h. On the m-cube with budget 2D−1, use the [last-tier ramp's witness](https://github.com/eliottcassidy2000/math/blob/bb5bf27a5319a2fdb69623389682ce8598d645a8/research/hardy-gilbreath-pascal-last-tier-entire-frontier.md) at width m−1, which has q−1 outputs and exactly 2D−1 coefficients. Extend its values by zero at the last address. The newly inferred final coefficient cannot be zero: otherwise the full staircase would force q outputs. So the full coefficient count is 2D. Tensor the coefficients with the product of 1−x over the log₂ h new lowest bits. The last entire block of h coefficients is nonzero while the last block of h outputs is zero. Retaining M−s addresses discards exactly s coefficients without changing the q−1 outputs.

For sharpness at l=s, if there were ≤q−2 outputs, extend the observed values by zero as above. The completed coefficient support is at most 2d. If it is <2d the staircase already contradicts the output count. If it equals 2d all s of the omitted coefficients are nonzero. Now change the completed value at the highest address alone to cancel the top coefficient. The signed inverse is triangular and that one change affects exactly that coefficient. This leaves at most 2d−1 coefficients and adds at most one output, again contradicting the staircase. The argument works in all characteristics.
