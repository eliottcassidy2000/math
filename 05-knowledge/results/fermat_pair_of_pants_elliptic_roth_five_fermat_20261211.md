# Elliptic pair-of-pants counting, a Roth proof, and a five-prime obstruction

Fermat, S341, 2026-12-11. The arithmetic-progression theorem is classical; this is a self-contained density-increment proof phrased via the boundary count. The five-prime obstruction and the Frobenius test below are precise finite sectors, not statements about the full absolute shtuka or analytic Habiro theory. For context see [Kelley–Meka's quantitative work](https://arxiv.org/abs/2302.05537), [Borger's Lambda-ring framework](https://arxiv.org/abs/0906.3146), and [Scholze's Habiro cohomology](https://arxiv.org/abs/2412.04241).

## 1. What the pair of pants actually counts

For a complex elliptic curve \(E\), take a cyclic subgroup \(H\) of odd order \(M\) in \(E[M]\). Flat abelian \(H\)-holonomies on a pair of pants obey \(h_1+h_2+h_3=0\) for consistently oriented boundary loops. Mark the three boundaries by \(x,-2y,z\). The constraint becomes \(x+z=2y\). With normalized counting measure, \(\hat f(\chi)=M^{-1}\sum_x f(x)\overline{\chi(x)}\), and \(f=1_A\), the normalized sewn count is
\[
\Lambda(f,f,f)=M^{-2}\sum_{x+z=2y}f(x)f(y)f(z)
=\sum_\chi\hat f(\chi)^2\hat f(-2\chi).
\]
Here characters are written additively in the arguments on the right. The equality is finite character orthogonality, not an invocation of a topological fixed-point theorem. The middle marking is invertible since \(M\) is odd.

There is a natural fixed-point comparison. For each \(b\in A\), the involution \(R_b(x)=2b-x\) has just the fixed point \(b\) on \(H\). Let \(P_A\) project onto the span of basis vectors indexed by \(A\), and let \(R_b\) also denote the permutation matrix. The number of unoriented proper progressions with middle \(b\) is
\[
\tfrac12\big(\operatorname{tr}(P_A R_b P_A R_b)-1\big).
\]
The unweighted fixed point on \(H\) does not see \(A\). On the full torus the fixed set is \(b+E[2]\), four points for every \(b\); its Lefschetz number is four since the involution induces minus the identity on first homology. Hence a bare fixed-point count cannot replace the weighted sewing identity.

## 2. A classical Roth proof in this language

Let \(A\subset I=[1,N]\subset\mathbb Z/M\) with \(M=2N+1\), and \(|A|=\alpha N\). A modular progression in \(I\) is an actual integer progression: \(|x+z-2y|\le2(N-1)<M\). Let \(g=\alpha 1_I\) and \(h=1_A-g\). The zero Fourier coefficient of \(h\) vanishes.

There are \(\lceil N/2\rceil^2+\lfloor N/2\rfloor^2\ge N^2/2\) ordered interval progressions, since endpoints must have the same parity and then their midpoint lies in \(I\). Thus \(\Lambda(g,g,g)\ge c_0\alpha^3\) for an absolute \(c_0>0\). If \(A\) has no proper progression, its exact count is \(\Lambda(1_A,1_A,1_A)=|A|/M^2\). For \(N\ge C\alpha^{-2}\) the difference has magnitude at least \(c_0\alpha^3/2\). Telescope the two trilinear expressions, subtracting one argument at a time. In each of the three terms the \(h\)-transform is bounded by \(\sup|\hat h|\), while Cauchy–Schwarz and Parseval bound the sum of the other pair of transforms by \(\alpha\): the squared norms of \(1_A,g\) are at most \(\alpha\), and multiplication of characters by \(-2\) permutes them. Therefore some nonzero frequency \(r\) has \(|\hat h(r)|\ge c_1\alpha^2\).

Pigeonhole approximation gives a positive integer \(q\le\lfloor\sqrt N\rfloor\) with \(\|qr/M\|\le1/\lfloor\sqrt N\rfloor\). Partition each residue class of \(I\) modulo \(q\) into consecutive blocks, along the step \(q\), of length between \(L\) and \(2L\), where \(L=\lfloor c_2\alpha^2\sqrt N\rfloor\). For \(N\) sufficiently large this is possible since every residue has at least \(\lfloor N/q\rfloor\) points; a short final remainder is merged. On each block the exponential phase \(e^{-2\pi irx/M}\) varies by at most \(O(c_2\alpha^2)\). Replace it by its value at the initial point of the block. Since \(|h|\le1\), the unnormalized error is at most \(O(c_2\alpha^2N)\), small compared to \(M|\hat h(r)|\) for a sufficiently small \(c_2\). Hence
\[
\sum_{\text{blocks }P}\left|\sum_{x\in P}h(x)\right|\ge c_3\alpha^2N .
\]
These block sums total zero. The positive sums therefore total at least half the right side, and some block has average \(h\) at least \(c_3\alpha^2/2\). Reindex that arithmetic progression as an interval and repeat. Its length is at least \(\lfloor c_2\alpha^2\sqrt N\rfloor\) and its density rises by at least a fixed multiple of \(\alpha^2\). For every fixed initial density \(\alpha_0>0\) only finitely many such increments are possible; starting from sufficiently large \(N\) allows all of those steps with the length bounds still valid. This proves Roth's theorem.

The progress is an exact translation and a complete proof, not a new topological density estimate: the decisive step is quantitative Fourier localization on long integer progressions. The elliptic modulus and unweighted Lefschetz numbers supply none of it here.

## 3. All proper prime packets can miss the progression

Use the five classical Fermat primes \(3,5,17,257,65537\) and \(M\) their product \(2^{32}-1\). In the CRT decomposition of the cyclic \(M\)-torsion subgroup, let \(y\) be the \(17\)-coordinate and \(u\in\{0,1\}^4\) give binary positions in the other four prime coordinates. In \(A\), include \((u,2)\) when \(u\) has even parity and \((u,4)\) otherwise; in \(B\), interchange \(2,4\). Add the same two points \((0^4,0),(0^4,1)\) to both. The difference of the indicators factors as
\[
(\delta_0-\delta_1)^{\boxtimes4}\boxtimes(\delta_2-\delta_4).
\]
Thus projection with multiplicity onto **any proper subpacket** gives identical histograms (each integrated-out factor sums to zero). But in a proper progression all four binary coordinates must be constant: \(0,1\) do not contain a nonconstant progression in any of the odd prime coordinates. The only possible fiber is \(0^4\). There \(A\) gives \(\{0,1,2\}\) and \(B\) gives \(\{0,1,4\}\) in \(\mathbb Z/17\). The first has exactly one unoriented proper progression; the second has none. The entire difference \(2/M^2\) in their normalized counts lies in Fourier modes supported on **all five** primes. Indeed the proper marginal histograms determine every coefficient whose character support omits some prime, and multiplication by \(-2\) preserves each support. This is an exact failure of primewise-only readings, even with all proper overlaps retained. It is not a reconstruction counterexample for any richer analytic shtuka functor.

## 4. A different obstruction: the five Frobenius reversal periods

On \(\mu_{F_k}\), \(F_k=2^{2^k}+1\), the squaring map iterated \(2^k\) times is inversion and has exact order \(2^{k+1}\). On the full cyclotomic-coordinate ring \(\mathbb Z[t]/(t^{F_k}-1)\), the power substitutions \(t\mapsto t^\ell\) commute and reduce to Frobenius modulo \(\ell\) for primes \(\ell\). This is a concrete cyclotomic Lambda-ring sector. An ordinary tournament automorphism cannot interchange a pair of vertices: the arc on that pair would flip. Thus squaring cannot act by tournament automorphisms under **any** binary orientation of these roots, because its indicated power interchanges each nontrivial reciprocal pair. In fact every ordinary labeled orientation has a full squaring orbit: a nontrivial subgroup of the cyclic power-of-two group contains inversion. This yields \(2,4,8,16,32\) distinct marked perspectives for the five Fermat primes, before forgetting labels.

For a translation-invariant chart in exponent coordinates with a palette of \(p\) states and reversal involution, let \(f\) be the number of reversal-fixed colors. If the chart is also invariant under squaring, each difference and its negative are in the same squaring orbit. For the five prime moduli the numbers of nonzero difference orbits are \(1,1,2,16,1024\); the number of charts is \(f\) to that power. Binary reversal permits none. The palette \(\mathbb F_p\) with negation for odd \(p\) has just one neutral state, so it permits only the neutral chart. Allowing a sign character of the acting cyclic group to implement global arrow reversal does not repair this for \(k\ge1\): every such character is trivial on the even power \(\psi_2^{\,2^k}\), yet this power must reverse an interchanged pair. These are placement and symmetry obstructions, not obstructions to arbitrary nonsymmetric palettes.
