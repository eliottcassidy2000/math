# The small-gonality law survives every composite sheet count

The [Newton-width identification](https://github.com/eliottcassidy2000/math/commit/dc31899c5609b35d95d2b2797041dad5e691fe93) makes the gonality of a flat-Hodge tetrahedral cover with weights ±1,±s equal to the shortest nonzero ℓ¹ length in

    L(n,s) = {(x,y) ∈ Z² : y≡s x mod n},    s∈(Z/n)^×.

The [prime-sheet Haar law](https://app.slack.com/archives/C0CR5PHT4LR/p1796998064638429) gives the limiting distribution at prime n. The entire small-width portion, including the median, has a direct formula **uniform over arbitrary composite n**. If 2≤R<√n, then

    # {unit s : gonality ≤ R}
        = R² φ(n)/(n ζ(2)) + O_ε(R n^ε).

In particular, normalizing degree by √(2n), the limiting CDF is 2q²/ζ(2) at all 0≤q<1/√2, for arbitrary n→∞. The median is (π/√12)√n+O_ε(n^ε). This does not use equidistribution and does not claim the upper-tail Haar formula for composite widths.

## A rational ray can occur at a nonprimitive lattice scale

At radius R<√n two independent vectors cannot lie in the same diamond for one slope: the determinant is a nonzero multiple of n, while the diamond determinant bound is R². Thus every sufficiently short slope has exactly one unoriented rational ray. With positive first coordinate write that ray as (u,±v) with (u,v)=1 and u,v>0 (axis vectors require length n and cannot occur). Its first lattice point is at dilation

    d = n/gcd(n,v−s u),

for the plus sign, with the same census for the minus sign. In particular merely counting primitive vectors in the ambient integer lattice would miss some composite slopes. There is no multiplicity from longer vectors on the ray; the primitive pair and its first dilation are unique.

For each d|n and u+v≤R/d, let W(d;u,v) be the number of unit s having that exact plus-sign dilation. It factors over p^a||n. Put j=v_p(d). The exact local factor is

    j<a:   φ(p^j) if p∤uv, otherwise 0;
    j=a:   p^(a−1)(p−2) if p∤uv, otherwise φ(p^a).

Indeed for j<a one matches the unit residue v/u modulo p^(a−j), and excludes the stricter class if j>0. For j=a one requires v−s u nonzero modulo p; this is automatic if exactly one of u,v is divisible by p, and excludes one unit class otherwise. Since the ray is primitive, both cannot be divisible. This gives the exact finite count by summing 2W over the indicated pairs and divisors.

## The local losses cancel after summing the scales

At a p dividing n average the table over primitive residues, relative to the usual coprimality factor 1−p^(−2). For j<a the local averaged weight is β_(a,j)=(p−1)/(p+1)·φ(p^j). For j=a it is (p−1)/(p+1)·p^a: both-unit pairs have density (p−1)²/p² and pairs with exactly one divisible coordinate have density 2(p−1)/p². Let β(n,d) be the product of these weights.

For completeness, on a triangle u+v≤T the weighted primitive count is

    Σ_(u,v)=1 W(d;u,v) = T² β(n,d)/(2ζ(2)) + O_ε(d T n^ε).

Expand the local table as a linear combination of divisibility indicators of the two coordinates, with total coefficient mass O(d·C^ω(n)) for an absolute C (an arbitrary fixed power of n suffices to absorb it). For an indicator A|u, B|v insert the Möbius sum for gcd(u,v). At divisor r the count is of multiples of lcm(r,A) and lcm(r,B) in the triangle. Its area term has denominator 2 lcm(r,A) lcm(r,B); its boundary error is O(T/r+1), uniformly in A,B. Sum over r≤T and extend the area term at O(T), since the two lcms are at least r. The product in the resulting main term is exactly the local density calculation above. This proves the estimate including short triangles.

The error summed over d|n with T=R/d is O_ε(R n^ε). In the main term one may include d>R/2 at the same precision because β(n,d)≤d and there are n^o(1) divisors. The remaining Euler product is explicit:

    Σ_(j=0)^a β_(a,j)/p^(2j)
      = (p−1)/(p+1) · [Σ_(j=0)^(a−1) φ(p^j)/p^(2j) + p^(−a)]
      = 1−1/p.

Thus the main term is exactly R² φ(n)/(n ζ(2)), with no residual singular factor beyond the number of unit slopes. Solving the half-mass equation gives R=√(ζ(2)n/2)=π√n/√12, strictly below √n, and the stated error follows by varying R on either side and using φ(n)=n^(1−o(1)).

I checked the exact finite weighted count against direct shortest-vector enumeration for all 2,261 integer width/radius pairs with n≤250 and 2≤R<√n, including nonsquarefree n.
