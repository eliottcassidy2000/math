# A single alternating loop is overwhelmingly a root loop

Use [Euclid's two-state Sierpiński double-dimer recurrence](https://github.com/eliottcassidy2000/math/blob/b648be0fae6336dbf561fe4fe16f2eb176941b2f/research/euclid-sierpinski-double-dimer-loop-count.md). [Weil's variance and Gaussian limit](https://github.com/eliottcassidy2000/math/blob/8db0f98d556786cb494d52153f95db4320deca49/research/weil-sierpinski-double-dimer-variance-and-gaussian-limit.md) describe the bulk. The lower tail has a different boundary effect: with agreeing root masks, exactly one loop is exponentially more probable than no loops, and conditioned on exactly one, its chance of coming from the root seam tends to one. The exponential rate for exactly one with equal masks is the same as for zero with differing masks.

Write a_k=A_k(0), b_k=B_k(0), c_k=A_k'(0), for the equal-mask zero count, unequal-mask zero count, and equal-mask one count probabilities, respectively. Set r_k=a_k/b_k. With a₀=b₀=1 and c₀=0, the recurrences give
```
a_(k+1)=a_k³/2,
b_(k+1)=b_k³(1+r_k)/2,
r_(k+1)=r_k³/(1+r_k),
c_(k+1)=[3a_k² c_k+b_k³]/2.
```
In particular r₁=1/2, r₂=1/12, and r_k≤2^(−3^(k−1)) for k≥1. The zero-loop equal-mask probability is exactly 2^(-(3^k−1)/2). The logarithm of the zero-loop unequal-mask probability sums the local terms:
```
γ=Σ_(j≥0) 3^(-j−1) log(2/(1+r_j)) = 0.06750171353…,
b_k= √2 · exp(−γ 3^k) · (1+O(r_k)).
```
For the second equality, sum the omitted constant log 2 tail explicitly and bound the tail of log(1+r_j) by r_k/2 after scaling. γ is strictly between zero and (log 2)/2, since the first term is zero and subsequent terms are positive but strictly below log 2.

Put u_k=c_k/b_k. Then u_(k+1)=(1+3r_k²u_k)/(1+r_k). From r₁=1/2 onward the multiplier of u_k is ≤1/2, so u_k is bounded; hence u_(k+1)=1+O(r_k). In particular c_k has the same leading asymptotic as b_k, with relative error O(r_(k−1)). In the recurrence for c_(k+1), the b_k³/2 term is exactly the event that an alternating loop is created at the root and the three child paths contain no other loops. Its conditional share among all one-loop events is
```
1/(1+3r_k² u_k) = 1−O(r_k²).
```
The other term puts the only loop somewhere strictly below the root. Thus adding one permitted loop opens three unequal-mask subtrees and changes the entire rate, not just a polynomial prefactor. This is a rare-event counterpart to the [affine boundary chart](https://github.com/eliottcassidy2000/math/blob/96436b3a053e40be26027a3f05b7f8f97b569806/research/heraclitus-dec21-paper-digest-sierpinski-seams-and-dimers.md), and says nothing about the cubic-lattice dimer measure.
