# Centered tangent tails have no odd-order corrections

The [fourth-order tangent tail](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) has no third-order term. In fact the signed weighted tail at integer tangent totals D=sk, for fixed p>0, has an all-orders expansion using only k^(-p-2-2j), j=0,1,…. This is a statement about asymptotic expansions, not convergence of the summed series.

Let n=k+1/2, h=1/n and v=U/s−n between −1/2 and 1/2. The two homogeneous branch deficits are represented by the analytic functions
```
H_±(h,v) = [(1±h/2)/h] · g(s(1+hv)/(1±h/2)),
g(z)=Mz−Δ(z).
```
The apparent pole at h=0 is removable since g(s)=g'(s)=0. For positive h, the left branch uses H_− and the right H_+. Their difference divided by h begins with a nonzero multiple of v: the leading terms of H_± are (s²g''(s)/2)h(v∓1/2)². Thus the true switch v_0(h) is analytic near zero by the implicit function theorem. The exact identity
```
H_±(−h,−v)=−H_∓(h,v)
```
makes the unique switch odd: v_0(−h)=−v_0(h).

Now integrate the left and right analytic branches with the actual dividing point v_0(h), using weight (1+hv)^(-p−2). The resulting analytic integral I_p(h) is odd: changing h to −h and reflecting v swaps the two integration intervals, preserves the weight and negates the integrand. For positive h it is precisely the true cell kernel integral with that weight. This sign argument must use the reflected branch integrals, not interpret the optimizer for negative h as a minimum. Multiplying by the outside scale n^(-p−2) shows that the signed contribution of a cell has an expansion involving only n^(-p−3−2j).

Finally the centered midpoint tail Σ_(m=k+1)^∞ (m−1/2)^(-a) has powers k^(1−a−2l) only. For any prescribed finite order this follows by integrating the Taylor series on each symmetric unit cell; only the even Taylor derivatives survive. Apply that procedure recursively to the remaining derivative sums, bounding the integrated Taylor remainder by the next inverse power. Combining with the odd analytic cell integral proves the asserted all-orders parity. In particular no fifth-order term follows the fourth-order correction, independent of its numerical coefficient.

This concerns the Gaussian coefficient atlas, not prime estimates.
