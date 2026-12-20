# An exact dyadic series for the long-overlap endpoint savings

[Erdős's renewal recursion](https://github.com/eliottcassidy2000/math/blob/455bf638091b45f86ed94a5219065e5745ef9249/research/erdos-gilbreath-long-aligned-overlap-endpoint-savings.md) can be summed in an explicit basis rather than truncated in the height index. Let 0<p≤1/2 be the zero-block probability and F_t the one-end saving tail for t≥1. Put a_j=2^(j+1)−1, and
```
d(a)=(1−p)p^a/(1−p^(a+1)),
c_0=1+p,
c_(j+1)=−c_j d(a_j)/(1−d(a_(j+1))).
```
Then
```
F_t = Σ_(j≥0) c_j p^(a_j t).
```
This is an alternating series with a doubly exponential truncation; its exponents are 1,3,7,15,31,… . The limit constant for the two independent ends is therefore
```
C(p) = 2 Σ_i c_i p^(a_i)/(1−p^(a_i))
       − Σ_(i,j) c_i c_j p^(a_i+a_j)/(1−p^(a_i+a_j)).
```

**Proof.** The renewal operator sends a pure exponential p^(at) to d(a)(p^(at)−p^((2a+1)t)) by evaluating its finite geometric sum. Thus its orbit of the forcing term p^t uses only the a_j exponents. Substitution matches the displayed coefficients. For uniqueness, on sequences measured in the norm sup_t |F_t|/p^t, the operator norm is at most d(1)=p/(1+p)<1. The probabilistic tail belongs to this space by the elementary union bound. For convergence, d is decreasing in a, and at p≤1/2 each coefficient ratio is at most d(1)/(1−d(3))≤5/14. The extra ratio p^((a_(j+1)−a_j)t) makes the term magnitudes decrease much faster. Substitution and both geometric summations are consequently absolutely justified. At fixed p the coefficient ratio itself is O(p^(a_j)), which gives double-exponential decay in the retained mode count.

If modes 0 through J are retained, the first omitted term bounds the error in F_t. Both full and truncated F_t lie in [0,1] (the first term is at most 3/4, and the truncated sums alternate with decreasing magnitudes). Hence the error for C is at most
```
2 |c_(J+1)| p^(a_(J+1))/(1−p^(a_(J+1))).
```
At p=1/2, retaining only the four modes 1,3,7,15 certifies C to error below 2.1·10^(−18); it gives 2.199706531848387… . The same formula gives 0.723600458391250… at p=1/4 and 0.300917950479425… at p=1/8.

The first new term of the one-end asymptotic is
```
F_t=(1+p)p^t − p(1−p^4)/(1−p^3) · p^(3t) + O_p(p^(7t)).
```
At small p the two-end mean expands as C(p)=2p+3p²+2p³+0·p⁴+4p⁵+O(p⁶); the quartic cancellation uses the second mode. These statements use the uniformly sampled overlap word, not a law for prime residues.
