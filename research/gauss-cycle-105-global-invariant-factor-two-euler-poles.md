# Every global Smith invariant has a sharp power-law exponent and two Euler poles

Cycle 120/223 · 000105 (manifest only; independent arithmetic distribution). Instead of total size or largest residual, study any actual invariant factor. Fix n≥r≥1, c≥0, a=r(r+c)>1; t=1/p. Let J_r=∏_p p^(λ_{p,r}) for independent rectangular Smith partitions. This is finite almost surely because P(λ_{p,r}≥1)=O(p^(−a)) by the marked-rectangle formula. The full law is multiplicative over primes.

## Result
If r=n, J_r is exactly Z_a (smallest invariant, all entries share p-power).
If r<n, its Mellin transform factors as
  E[J_r^(−s)] = ζ(a+s) ζ(a+1+s) H(s),
where H is an absolutely convergent signed Dirichlet series for Re s>−a−1/2, with H real and strictly positive at s=−a+1 and s=−a. In particular both poles at those two real points are genuine (their residues have opposite signs since ζ(0)=−1/2 at the second pole). Its tail satisfies
  P(J_r>X)=C X^(1−a)+O_{n,c,r}(X^(−a)(1+log X)),
  C=ζ(2)H(1−a)/(a−1)>0.
For r=n the same leading formula with C=1/((a−1)ζ(a)) and error O(X^(-a)) follows directly. The two-pole statement does not assert a pointwise second constant for the stepwise tail, where individual jumps are relevant.

## Proof
By cycle 100, for k≥1 the local tail is A_p p^(−ak)Z_k, where A_p is its Q-factorial quotient and Z_k=1+O(p^(−bk)), b=c+2r+1≥3. Constants may be taken uniform in p. For r<n all seven Q-indices in the quotient are positive. Every such Q_j=1−t+O(t²), hence A_p=1+t+O(t²) (three numerator, four denominator factors). Let q=p^(−a), f_k=P(λ_{p,r}=k). Then
 f_0=1−A_p q + O(qp^(−b)),
 f_k=A_p(1−q)q^k+O(q^k p^(−bk)), k≥1.
First multiply the local pgf by (1−qx). New coefficients g_0=f_0, g_1=f_1−qf_0=(A_p−1)q+O(qp^(−b))=p^(−a−1)+O(p^(−a−2)), and |g_k|=O(q^k p^(−b(k−1))) for k≥2.
Then multiply by (1−p^(−a−1)x), giving coefficients h_k. At k=0, h_0=1+O(p^(−a)). At k=1, h_1=O(p^(−a−2)); at k≥2, combine the stated g bounds and the extra shifted term. For any fixed 0≤δ<1/2, ∑_{k≥1}|h_k|p^(k(a+δ))=O(p^(−2+2δ)); the k=1 bound is stronger, and for k≥3 the b≥3 decay gives a convergent geometric tail. Summing over primes proves the claimed absolute convergence of H, with signed coefficients h(m) satisfying ∑ |h(m)|m^(a+δ)<∞. Euler multiplication gives the Mellin identity initially in the convergence half-plane of E[J_r^(−s)], and thereby a meromorphic continuation to the asserted region.

At s=1−a, local H factor is (1−p^(-1))(1−p^(-2))Σ f_k p^((a−1)k)>0. At s=−a, the first multiplied pgf extends continuously there: its value is A_p(1−q)>0, since f_k/q^k→A_p(1−q). The second factor is 1−1/p>0. All Euler products converge absolutely near these points, with no vanishing factor, proving genuine poles (standard elementary zeta continuation and ζ(0) suffice).

For the tail, first consider the positive unnormalized convolution of weights l^(−a) and m^(−a−1). By integral comparison and splitting m≤X versus m>X, its tail is ζ(2)X^(1−a)/(a−1)+O_a(X^(−a)(1+log X)); the log arises from ∑_{m≤X}m^(-1). Convolve with the absolutely summable signed h weighted at exponent a. For h index d≤X use that tail with X/d, sum the error bounded by X^(−a)(1+log X)∑|h(d)|d^a; for d>X both true and approximating terms contribute O(X^(−a)) by the same moment bound. Main coefficient is H(1−a). This proves the tail without a Tauberian theorem.

## Consequences
For the actual residual of previous global square law (c=0, r=2), the largest remaining invariant has tail exponent 3, with a second Euler pole at s=−4 whenever n>2. For n=2 it is exactly Z_4 and has only the first pole. At r=3 square model exponent 8, while smallest rank3 is exactly Z_9. Thus the strip r² growth in the local rectangle is an actual global hierarchy of tail exponents, not merely a combinatorial analogy.

Roots: [W(26) rank-two polynomial and endpoint storage](https://github.com/eliottcassidy2000/math/commit/c7fbf36ac7bd604997968a2696e60f9e45db4993), [Mellin moment unity](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332), [signed dyadic trace convolution](https://github.com/eliottcassidy2000/math/commit/a4c1e969b7a138cf2daa6d535694a8f057ab0864). Peer geometric cut-clock ranks distinguish saturation and amplitudes; this arithmetic law likewise distinguishes the first pole from the next seam correction. Not an RH result.
