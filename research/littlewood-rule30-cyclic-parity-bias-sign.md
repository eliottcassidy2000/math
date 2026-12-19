# The sign of the Rule 30 cyclic parity bias

The [cyclic parity rank law](https://github.com/eliottcassidy2000/math/blob/3c3a853b8d86d96a833fc51bae89dcde798baeaf/research/littlewood-rule30-cyclic-parity-syndrome-rank.md) determines the magnitude of the bias for the global Rule 30–difference discrepancy Q_n(x)=Σ_i(Dⁿx)_i(Dⁿx)_(i+1) on a uniform m-site ring. The sign also has a closed form. For n≥1, at the fair boundary n=2^(v₂(m)−1)−1 the bias is zero, with this exception relevant only when that integer is positive. Away from it:

* every even ring favors zero;
* an odd ring favors zero for m≡1,7 mod 8, and one for m≡3,5 mod 8.

The bias convention is E[(-1)^Q]. The results concern free binary ring tapes, not a single-seed center trace or primes.

## Odd circumference

For odd m, Dⁿ has image the even-sum subspace and induces its uniform measure. Introduce the two matrices
```
H₀ = [[1,1],[1,−1]],   H₁ = [[1,−1],[1,1]].
```
For t=0,1 the trace of H_t^m is Σ_y (−1)^(Q_0(y)+tΣ_i y_i), by assigning the sign for each directed neighboring pair to its transition. The even-sum weighted sum is half their trace sum. Here tr(H₀^m)=0, and tr(H₁^m)=2(√2)^m cos(mπ/4), giving the asserted sign.

## Even circumference

First take a power-of-two circumference e. In the nontrivial range n<e/2−1 the image of Dⁿ consists of polynomials divisible by (1+S)^n in F₂[S]/((1+S)^e), and its polar radical for Q_0 consists of multiples of (1+S)^(e−n−2). The latter follows by intersecting the image with ker D^(n+2), or by orthogonality to the image using the polar operator from the rank proof. On the image the quotient by this radical has dimension e−2n−2 and Q_0 descends.

Use the subspace of image polynomials supported only on even sites. It is totally singular because no two neighboring sites are both occupied. Its dimension is e/2−ceil(n/2): write the polynomial in S² and ask for divisibility by (1+S)^n. Its intersection with the radical has dimension floor((n+2)/2), by the same calculation at exponent e−n−2. Its quotient dimension is therefore e/2−n−1, exactly half the nonsingular dimension. A quadratic form with a totally singular half-dimensional subspace has positive character sum: sum first inside its cosets, so only the subspace itself survives by polar orthogonality. This proves the positive sign below the fair depth. Above the fair depth Q_n vanishes on the whole power-of-two ring, so the sign is again positive. The length-two case above depth zero is immediate.

For m=e u with u odd and e even, let π=Σ_(j=0)^(u−1) S^(je). This is a self-adjoint projection onto the e-periodic tapes and commutes with D. Its kernel is polar-orthogonal to its image, and D is invertible on the kernel: a constant tape in the kernel is zero. Thus the quadratic character sum splits across these two pieces, and the kernel factor does not change with n. At n=0 the full even ring has positive trace tr(H₀^m), and the periodic piece likewise has positive tr(H₀^e), because repetition u times is odd. Thus the kernel factor is positive, proving the even-ring sign rule. All signs were independently checked by summing over every tape through circumference 15 and every depth up to the circumference.
