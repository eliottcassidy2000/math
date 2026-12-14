# Factorial growth of the late-bank log series: indecomposable permutations

The [exact coefficients through order seven](https://github.com/eliottcassidy2000/math/blob/2a1fd8043d98cebff788cfb754416414af638df9/research/fermat_gilbreath_late_anchor_fourth_log_coefficient_20261214.md#through-order-seven-with-only-three-cutoff-shifts) grow rapidly. In fact, if the normalized late-bank saving is formally Σ κ_n ε^n with ε=1/log x, then
```
κ_n = (1/2−γ) n! [1−1/n+O(n^−2)],     γ=0.42071718617165… .
```
Thus the exact stationary series has radius zero, is eventually positive, and its factorial growth comes from **indecomposable permutations** in the prime-count normalization, not from any nonanalyticity of the moving clipping points.

Let b(ε) solve the compact middle mean condition ∫_[−2b,b] u e^u/(1+εu)du=0 near b(0)=a. The derivative with respect to b at (a,0) is a(t−4s)>0; a linear parameterization of the integration interval and the analytic implicit function theorem show b is analytic. Put f_b(v)=1/2−w_b(v), the deficit of the clipped dual, and define the compact defect
```
B(ε) = ∫ [ (1/2)·1_(v≤1) − f_(b(ε))(v) ] dv/(1+ε log v).
```
Its integrand is supported on the compact band [e^(−2b),e^b], with a possible break at 1. Integrate each piece in log coordinates on its own analytically moving interval. Thus B is analytic at zero and its Taylor coefficients b_j satisfy |b_j|≤C A^j. The [smooth optimum formula](https://github.com/eliottcassidy2000/math/blob/2a5688099117f4a8bd9d1a5a9cada9995f26e304/research/hardy_gilbreath_exact_late_bank_second_log_coefficient_20261214.md) gives the exact formal relation
```
Σ κ_n ε^n = 1/2 − B(ε)/H(ε),     H(ε)=Σ n! ε^n.
```
Here H is formal: its coefficients are the moments of −log v for 0<v≤1. The compact cancellation above is why B itself is analytic despite H's divergence. In particular b_0=1/2−γ>0, and κ_1=0 gives b_1=b_0.

A permutation of [n] is indecomposable if no proper first j positions contain exactly [j]. Write i_n for its count. Every permutation is a unique ordered sequence of indecomposables: cut at all such invariant-prefix positions and standardize the blocks. Therefore 1/H=1−Σ_(n≥1) i_n ε^n. Counting by first block gives i_n=n!−Σ_(j=1)^(n−1) i_j (n−j)!. Crude summation of j!(n−j)! first gives i_n=n!+O((n−1)!). Isolating j=1 and j=n−1, with every intermediate term summing to O((n−2)!) by reciprocal binomial bounds, sharpens this to i_n=n!−2(n−1)!+O((n−2)!).

The objective coefficient is κ_n=−b_n+Σ_(j=0)^(n−1) b_j i_(n−j). The analytic coefficient bound makes the sum for j≥2 of order (n−2)!: for j≤n/2 bound the factorial quotient by a geometric series with ratio 2A/n; above n/2 the exponential bound times floor(n/2)! is negligible. Using b_1=b_0 then gives the displayed asymptotic. A further consequence is that the Borel series G(z)=Σ κ_n z^n/n! has radius one, and as z↑1,
```
G(z) = b_0/(1−z) + b_0 log(1−z) + O(1).
```
This is only radial behavior at the first positive singularity, not a Borel-summation claim. The invariant-prefix decomposition is a combinatorial model for the normalization coefficients; it does not identify these permutation blocks with tournament classes or the live Gilbreath fold.
