# Fixed sources in Fermat's dyadic block comparison eventually see only k mod 2

This gives a clipped **linear propagator** rule for the early-source part of the [stationary single-cell forcing decomposition](https://github.com/eliottcassidy2000/math/commit/e0c6002c1e53f7201a529536c2057043eebffb6d). It does not predict the later nonlinear source rows or settle the Rule 30 prize.

Let L=1+X+X⁻¹ over F₂. For an integer source offset i and integer r, consider f_(i,r)(K)=[X^i] L^(2^K−r). For all sufficiently large K it has period dividing two in K. In fact:

- If r≤0 then f is eventually constant, equal to [X^i] L^(−r).
- If r>0, let M be the least power of two ≥r and define the **finite** polynomial
```
H_r(X)=(1+X)^r (1+X³)^(M−r).
```
Let H_r[j] denote its coefficient, extended by zero outside [0,3M). For 2^K>|i|+r and 2^K divisible by M,
```
f_(i,r)(K) = H_r[(i+2^K−r) mod 3M]
           + (i≥r ? H_r[(i−r) mod 3M] : 0).
```
All sums are XOR. To implement the first lookup only two slots are needed, since 2^K mod 3M is either M or 2M, alternating with K.

**Proof.** Use L^(2^K)=1+X^(2^K)+X^(−2^K). For r>0 the expansion at zero of L^(−r) is X^r H_r(X)/(1+X^(3M)), using (1+X+X²)(1+X)=1+X³ and Frobenius. The numerator has degree 3M−2r<3M. Its coefficient sequence divided by the displayed binomial is therefore exactly periodic on the nonnegative indices. Multiplication by the three Frobenius shifts gives the two stated terms (the third lies outside the half-line). If r≤0 just use that L^(−r) has finite support.

## Application to the two named blocks

Fix a dyadic block size B=2^b, an odd block lag p, and any **fixed finite** set of source rows after the cut. A source at relative time h and a sample at local time u in block j=2^k−1 contribute the kernel with K=k+b and r=B+h+1−u. The later sample in block j+p replaces r by r−Bp. This holds once samples are later than the source, which is automatic as k grows for fixed sources. The spatial site only affects i. Hence their entire difference, after taking the chosen lane XOR, is an eventually two-periodic sequence in k, with its two bits given by the finite mask above. It need not be zero. This answers which *fixed* source terms survive the comparison without ever reading the subsequent nonlinear orbit.

The forcing decomposition can therefore be organized as inherited clock plus a finite early-source signature plus the genuinely growing source range. If the difference has any variation within one k-parity subsequence at arbitrarily large k, no single finite set of source rows can explain it. Conversely this calculation does not prove that the growing range fails to cancel the inherited clock. It is an exact separation of terms, not a faster method for producing Rule 30 center values.
