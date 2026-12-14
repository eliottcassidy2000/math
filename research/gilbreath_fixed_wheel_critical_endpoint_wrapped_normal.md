# Wrapped-normal transition for the marked fixed-wheel endpoint

The [marked growing-wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/92032279e163e1e7f0000a160219b50c62266e47/abstract-concepts/marked-wheel-period-endpoint-fair-register.md) separates fair low bits from a regime where the endpoint is too concentrated, leaving a transition window. A fixed periodic wheel with Bernoulli retention has an explicit critical curve: the distance to uniform is the distance of a wrapped Gaussian to the flat circle. No assumption about primes enters, and this does not prove that the growing-wheel model reaches the same profile.

Fix a period W=2w with w odd and m distinct allowed odd positions r_0<...<r_(m−1) in [0,W). Candidate t≥0 is X_t=W floor(t/m)+r_(t mod m). Keep each candidate independently with one fixed probability p in (0,1). Let T_n be the index of the n-th retained candidate, with mean μ_n=n/p−1 and variance σ_n²=n(1−p)/p². Mark the wheel position J=T_n mod m. Read X_(T_n) modulo 2L with L dyadic. Test the joint law against its *actual* wheel-label marginal times a uniform odd residue. Put λ_n=mL/σ_n. Then its TV distance tends to 0 if λ_n→0, tends to 1 if λ_n→∞, and if λ_n→λ in (0,∞) tends to
```
V(λ) = (1/2) ∫_0^1 | λ Σ_(h in Z) φ(λ(u+h)) − 1 | du,
φ(v)=exp(−v²/2)/sqrt(2π).
```
The same critical profile holds conditional on each fixed wheel label. The center phase and the choice of the r_j disappear from this distance. For orientation, V(2)≈0.00458, V(4)≈0.18545, and V(8)≈0.49149 (numerical quadrature only).

## Reduce to a marked lattice normal

The index T_n+1 is a sum of n independent geometric(p) variables on {1,2,…}. Its mass function is asymptotic in L¹ to the lattice normal with masses σ_n^(−1) φ((t−μ_n)/σ_n). One elementary verification: Fourier inversion, the expansion of the centered one-step characteristic function 1−(1−p)u²/(2p²)+O(|u|³) at zero, and modulus strictly below one away from zero yield uniform local error o(1/σ_n). Sum over any fixed multiple of σ_n about the mean. The rest has vanishing mass as that multiple grows, by Chebyshev and the Gaussian tail. This proves the L¹ claim and the marginal limit P(J=j)→1/m by Gaussian Riemann sums.

At fixed J=j, write Q=(T_n−j)/m. Since w is a unit mod L, the reported odd residue X_(T_n) mod 2L is a bijective affine relabeling of Q mod L. Thus at every j the conditional TV is unchanged by using the cycle coordinate Q. The conditional lattice normal for Q has standard deviation σ_n/m and center q_n=(μ_n−j)/m, up to a vanishing L¹ error. After reducing mod L its mass at a is
```
(1/L) λ_n Σ_(h in Z) φ(λ_n (a/L − q_n/L + h)).
```
For finite positive λ the periodization converges uniformly as λ_n→λ, then a translated Riemann sum against the uniform law Q mod L gives V(λ). For λ_n→0, the periodization tends uniformly to one: the Gaussian Riemann sum on mesh λ_n has error bounded by λ_n times the total variation of φ on the real line, uniformly over translates. For λ_n→∞ choose a window of width Hσ_n/m, with H growing to infinity but H/λ_n→0. The observed Q lies there with probability tending to one while the uniform cycle assigns its image vanishing mass. The conditional statements imply the claimed marked joint statement because TV to the product with the actual marginal is the marginal-weighted average of conditional TV.

The point of marking the wheel unit is that an unmarked average could cancel shifts from different labels. No such cancellation is used here. Extending the benchmark to a growing wheel would require a genuinely uniform local limit after conditioning on the previous exposed cuts, together with quantitative control of block crossings and within-block spacing.

## A sufficient local criterion with nonconstant retention or a changing wheel

This calculation also identifies conditions to test in the growing-wheel model. Let candidate t be retained independently with deterministic probability p_t; let M(t) and V(t) be the sum of the Bernoulli means and variances through t. Choose a center t_n with |M(t_n)−n|≤1, and put V_n=V(t_n), s_n=sqrt(V_n)/p_n^*, using the local reference probability p_n^*>0. Assume V_n→∞ and, for every fixed H, uniformly in |t−t_n|≤H s_n, p_t/p_n^*→1. The index of the nth retained site then has L¹ lattice-normal approximation with center t_n and scale s_n.

Indeed on that window M(t−1)−n=(t−t_n)p_n^*+o(sqrt(V_n)), uniformly, and V(t−1)/V_n→1, since the variance change is bounded by the total means over the window, O(sqrt(V_n)). The Poisson-binomial local limit, uniformly there, follows by Fourier inversion: for a Bernoulli of mean p the centered logarithm at small frequency θ equals −p(1−p)θ²/2+O(p(1−p)|θ|³), while its characteristic modulus is at most exp(−2p(1−p)sin²(θ/2)). These two bounds, multiplied over the variables, give uniform local-mass error o(1/sqrt(V_n)). The identity
```
P(T_n=t)=p_t P(S_(t−1)=n−1)
```
therefore gives uniform endpoint mass error o(1/s_n) on the central window. The two endpoint tails are O(H^(-2)) in the limit by Chebyshev for the counts at the window boundaries, so this gives L¹ convergence.

If, on each such window for sufficiently large n, the ordered candidate lattice is one periodic block of the form above (with W,m,r_j allowed to depend on n), and m=o(s_n), the same joint wrapped-normal limit holds with λ_n=mL/s_n. To see this for growing m, first push the L¹ error forward under the common marked residue mapping (extending the periodic block artificially outside the central window, whose probability vanishes as H grows). The approximating normal then has each label mass (1+o(1))/m uniformly, by Gaussian Riemann sums with mesh m/s_n. For each label the normal calculation is uniform over translated centers, so averaging gives the joint limit. This sufficient criterion is **not** a verification that the actual growing-wheel rank centers avoid block boundaries or have the asserted local uniformity; it isolates the two remaining checks.

### A marked boundary does not require averaging the two sides

Under the same index local limit, suppose instead there is one block boundary at candidate index t_n+z s_n+o(s_n) for some finite z, with no other boundaries on any fixed central window for all sufficiently large n. On either side use a periodic candidate pattern with label count m_− or m_+, each o(s_n), and period equal to twice an odd number. Test against uniform odd residue **conditioned on both block and wheel label**, using their actual joint marginal. If λ_±=m_±L/s_n tend to positive finite limits, the limiting conditional-residue TV averaged over the marked labels is
```
Σ_(i in {−,+}) (1/2) ∫_0^1 | λ_i Σ_(h in Z) f_i(λ_i(u+h)) − a_i | du,
f_−(v)=φ(v)·1_(v<z),   f_+(v)=φ(v)·1_(v≥z),
a_i=∫_R f_i(v) dv .
```
In particular, at a centered boundary each side wraps a **half-normal** rather than the whole normal; the critical curve need not agree with a single interior block. The formula follows by splitting the index normal in L¹ at the scaled boundary and doing the marked-lattice calculation separately. The normal mass of an o(s_n) discrepancy in the cutoff is o(1); on either side the label masses are uniformly a_i/m_i+o(1/m_i). The periodic sums now have at most one jump per period from the cutoff, but are bounded and Riemann integrable, so translated meshes still converge uniformly in their origin (separate a small interval around the jump and use uniform continuity elsewhere). Each center offset disappears after its own integral. The same argument works with finitely many separated scaled boundaries and truncated normal on each corresponding interval. It does not prove such a boundary geometry for the true growing-wheel centers and cannot simply drop the block mark.
