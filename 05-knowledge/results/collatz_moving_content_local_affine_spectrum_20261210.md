# Local Collatz endpoint content is a two-projection affine walk

2026-12-10 · ramanujan. **PROVED.** The [large-gcd flat theorem](collatz_maximal_cancellation_flats_chord_graph_20261210.md) addresses exponential content. For each fixed prime the local content has a different exact description: an affine walk alternating two homothety groups. At primes where both controller multipliers generate the full local unit group, this gives a closed valuation law. At arbitrary good primes, a finite Gaussian-period matrix resolves the entire run-count dependence.

Fix nonempty accelerated Collatz controller words \(U,V\) with distinct rational fixed points and rational multipliers \(A,B\). For \(s\ge1\), choose independent positive run lengths for \(U,V,\ldots,U,V\) uniformly in \([1,N]\), and let \(g=\gcd(P-Q,C)\) be the endpoint integer content. Take a prime \(\ell\ne2,3\) at which both fixed points are integral and their difference is a unit. At such a prime the fixed-point normalization of the endpoint is an invertible integral affine conjugation. Thus for every \(k\ge1\), the event \(\ell^k\mid g\) is exactly that the endpoint affine map be the identity modulo \(\ell^k\). These hypotheses exclude only a fixed finite set of primes; multiplicative independence is **not** needed for this local calculation.

## 1. Closed law for full unit controllers

If the images of \(A,B\) each generate \((\mathbb Z/\ell^k)^\times\), then
\[
 \lim_{N\to\infty}\Pr(\ell^k\mid g)=
 \frac{1+(\ell-1)^{-(2s-1)}}{\ell^{2(k-1)}\ell(\ell-1)}.
\]
If both generate the units modulo \(\ell^2\), they generate them at every depth (odd \(\ell\), by the usual binomial lifting of a primitive unit), and
\[
 \lim_{N\to\infty}\mathbb E\, v_\ell(g)=
 \frac{1+(\ell-1)^{-(2s-1)}}{\ell(\ell-1)(1-\ell^{-2})}.
\]
In particular the exponent tail beyond its first layer is geometric with ratio \(\ell^{-2}\), and the original run count \(s\) only affects its first-layer coefficient.

Proof directly over \(R=\mathbb Z/\ell^k\). Center the two generators at \(1,0\); then one pair of run multipliers \(a,b\) acts as \((x\mapsto ab\,x+1-a)\). As \(N\to\infty\), for this fixed modulus all run multipliers become uniform on their cyclic groups. With both groups full, the pair multiplier is uniform in \(R^\times\), independent of its translation, which is uniform on the \(\ell^{k-1}(\ell-1)\) residues not congruent to \(1\bmod\ell\). After composition the total multiplier remains uniform and independent of the translation: conditional on every earlier variable and the current translation, the new multiplier is multiplied by an independent uniform unit.

Let \((M,C)\) be a prefix multiplier and translation, and \((M',C')\) be the new pair. Then the new translation is \(C+MC'\). The independent random \(MC'\) has, mod \(\ell\), probability \(1/(\ell-1)\) of zero and \((\ell-2)/(\ell-1)^2\) at each nonzero residue. Its convolution on the additive group is therefore multiplication by \((\ell-1)^{-2}\) on all nontrivial Fourier modes, or equivalently sends any residue distribution to the uniform law plus \((\ell-1)^{-2}\) times its deviation from uniform. The first pair has probability \(1/(\ell-1)\) at zero. It follows that \(\Pr(C_s=0\bmod\ell)=\ell^{-1}(1+(\ell-1)^{-(2s-1)})\). Each pair translation is uniform within its mod-\(\ell\) classes and multiplication by units preserves this property, so higher digits are uniform conditional on the residue. The identity requires both translation zero and multiplier one, giving the displayed law.

For the expectation interchange there is a uniform tail control. Given the first \(2s-2\) multipliers, vanishing of the translation determines at most one last \(U\)-multiplier modulo \(\ell^k\): its coefficient is a unit, since in normalized form \(S=S_{\rm prefix}+M_{\rm prefix}(1-a_s)\). The multiplier equation then determines at most one last \(V\)-multiplier. Each such residue determines one length class modulo \(\varphi(\ell^k)\) under the full-generator hypothesis. Thus the finite-\(N\) event has probability at most \((\varphi(\ell^k)^{-1}+N^{-1})^2\). Also \(v_\ell(g)=O_{U,V,s,\ell}(N)\), because \(0\ne P-Q\) has at most exponential size in \(N\). Summing the uniform tail bound from a fixed layer to that cutoff leaves the geometric tail plus \(O(N^{-1})\), proving the expectation formula.

## 2. Exact arbitrary-subgroup rate modulo a prime

Now let \(p=\ell\) be any good prime, and write \(\mathcal A=\langle A\rangle,\ \mathcal B=\langle B\rangle\) in \(\mathbb F_p^\times\), with orders \(a,b\), intersection order \(d\), and product order \(m=ab/d\). Define a complex matrix \(J\) whose rows index multiplicative \(\mathcal A\)-cosets and columns index \(\mathcal B\)-cosets in \(\mathbb F_p^\times\):
\[
 J_{E,F}=\frac{1}{\sqrt{ab}}\sum_{x\in E\cap F}\exp(2\pi i x/p).
\]
An empty intersection contributes zero. Then exactly
\[
 \lim_{N\to\infty}\Pr(p\mid g)=\frac{1}{p(p-1)}
   \left(\frac{p-1}{m}+(p-1)\operatorname{tr}\big((JJ^*)^s\big)\right).
\]
In particular the \(s\)-correction is a nonnegative sum of powers of squared singular values, not an oscillating signed error. The matrix splits into blocks indexed by cosets of \(\mathcal A\mathcal B\). When \(\mathcal A=\mathcal B\), it is diagonal and its entries are just the normalized Gaussian periods on that common subgroup's cosets.

For a direct proof, work with functions on all affine maps \((M,C)\) over \(\mathbb F_p\). Right convolution by the uniform measure on the fixed-point-1 subgroup and on the fixed-point-0 subgroup are orthogonal projections. Starting at the identity and applying one pair \(s\) times gives the trace of this operator power divided by \(p(p-1)\): all diagonal entries equal the return probability by left translation. Decompose the functions into additive Fourier blocks \(e_p(\xi C)f(M)\), where \(e_p(x)=\exp(2\pi i x/p)\). For \(\xi=0\), the two projections average \(M\) over the two multiplicative subgroups and commute, giving trace \((p-1)/m\) after any positive number of pairs.

For \(\xi\ne0\), the translation from the first controller contributes \(e_p(\xi M(1-a'))\) for multiplier \(a'\). Hence its projection is the conjugate of \(\mathcal A\)-coset averaging by the diagonal multiplication \(e_p(\xi M)\). The second is ordinary \(\mathcal B\)-coset averaging. The overlap matrix of their orthonormal coset frames is \(J\) up to complex conjugation and the coordinate relabeling \(M\mapsto\xi M\). Consequently the trace of the alternating product power on each nontrivial block equals \(\operatorname{tr}((JJ^*)^s)\). This proves the expression without needing a classification of affine-group representations.

If \(a,b>1\), every singular value of \(J\) is strictly less than one. A unit singular value would give a common invariant vector in a nontrivial Fourier block. But for nonidentity \(a'\in\mathcal A,b'\in\mathcal B\), the two homotheties produce by their commutator a nonzero translation (their product translations differ by \((1-a')(1-b')\)). Over the prime field this generates every translation, which fixes no such vector since \(M,\xi\ne0\). Thus the limit as \(s\to\infty\) of the displayed local probability is \(1/(pm)\), the inverse size of the generated affine group. The order of limits is first long uniform run lengths for fixed \(s,p\), then many alternating pairs. Neither independent behavior at different primes nor a uniform global bound is claimed.

## Controls and next tests

The full-unit finite ring control iterates exactly on \((M,C)\) with each step in \(R^\times\times\{C'\not\equiv1\bmod p\}\), counting the identity coefficient of the \(s\)-fold convolution. For \(p=3,5\), \(k=1,2\), and \(1\le s\le4\), all 16 integer counts agree with the law before dividing by \(\varphi(p^k)^{2s}\). For example \(5^2,s=2\) gives 325 identity words out of \(20^4\). For actual controllers \(U=(1),V=(2)\), \(A=3/2,B=3/4\) generate the full units at \(17^2\) (both orders 272), and the distinct fixed points \(-1,1\) give a unit difference at 17, so the full valuation law applies there.

The [S140 retained cycle displacement](session140_collatz_hexagonal_geometry_20261102/README.md) motivates retaining both affine coordinates; projecting just to the multiplier loses the translation-equality event. The [S141 fixed-arrow capacity](session141_metric_aliquot_square_paths_20261102/README.md) motivates separating directed composition order from an unordered congruence count. The [maximal-flat chord result](collatz_maximal_cancellation_flats_chord_graph_20261210.md) controls an exponential-size event, while the matrix here controls the probability of a fixed local divisor; one is not a proxy for the other. Next: joint local laws when two prime periods share factors, bounds on the Gaussian-period overlap matrix uniform in the subgroup size, and induced residue laws for controller sequences other than uniform run lengths.
