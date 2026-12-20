# Finite-height control for rational detuning of rectangular page spread

Let h,k be fixed coprime positive integers, let b,c be the shore sizes, and write e=hc−kb. Assume b/c stays in a fixed compact subinterval of (0,∞). Put n=min(b,c). If D(h,k,e) is the phase-surface spread-three density in [Shannon's resonance theorem](https://github.com/eliottcassidy2000/math/blob/ba173053dfbb2c5dee36f8a84e7635d84c72284c/research/shannon-erdos-page-spread-all-rational-resonances.md), the exact finite-board proportion of counts with spread three is
```
D(h,k,e) + O_{h,k,aspect}((|e|+log(2n))/n).
```
This estimate is uniform in the integer e: no assumption that the detuning is fixed. In particular, if |e|=o(n) and e avoids 0, h, −k, h−k, ±(h+k), the density is quantitatively 1/2. This extends the [near-square estimate](https://github.com/eliottcassidy2000/math/blob/c725c8ea86b31289d867867aab859cadf83e259b/research/erdos-rectangular-page-spread-fixed-gap-closed-density.md).

Let a=bj+r, x=r/b, t=(j+x)/c and y={a/c}. For the j-th row the exact phase expression is
```
y = { (h/k)x + (h/k)(j mod k) − (e/k)t }.
```
Equivalently the phase condition is h x−k y=e t mod 1. In particular bank j mod k carries one of the k branches of the resonant surface. With t and x independent uniform on [0,1], averaging these k equally weighted branches is the uniform surface law used in the resonance theorem.

**Finite margin versus continuous test.** In the actual j row the slope of y before wrap is b/c, and it has only O_aspect(1) discontinuities. As in the near-square calculation the two aggregate tests differ from their normalized versions only within O(1/n) of t=x or t=y and within O(1/(nt)+1/(n(1−t))) of x+y=1, after discarding unmixed margins at cost O(1/n). The three linear test functions have slopes bounded away from zero on continuity intervals (for t−y its absolute slope is (b−1)/c). Summing their one-dimensional exceptional strip bounds along all j gives O(log(2n)/n), again independent of the detuning.

**Phase grid versus surface.** On each bank, adjacent j's are k apart. Freeze t at j/c; on that row this shifts the unwrapped y by at most |e|/(kc). Also use the same frozen value on a continuum t interval of length k/c adjoining j/c in that bank. The y change on that interval is at most |e|/c. For fixed t and bank the unwrapped y is affine in x with slope h/k, so crossings of the wrap lines and the criterion lines occur at O_{h,k}(1) points; the slopes of t−x, t−y, x+y−1 are bounded away from zero. If |e|/c is not small the asserted bound is immediate; otherwise the phase discrepancy is confined to a union of x-intervals of total length O_{h,k}((|e|+1)/c). Counting on the x-grid adds O_{h,k}(1/b) per row. Missing or partial intervals at the two ends of each t bank have total probability O(k/c). Thus the exact finite phase grid and the uniform surface differ by O_{h,k}((|e|+1)/n); combining proves the theorem.

This is a finite-height comparison for the two-sided single-omission host only, not a solution of Erdős #600 or #1033.
