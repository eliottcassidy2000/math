# BSD proof-method notebook: rank and integral gluing of the finite Frobenius Gram bank

Scope: an exact finite-field companion to the [OpenAI BSD rank manuscript](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf), not a reconstruction of its characteristic-zero category or a proof of rank equality. The manuscript claims the rank equality over Q, not the general leading-coefficient formula.

## What to carry over from the proof

- §1.3.1, Example 1.5: subtract the two fiber components of a Frobenius graph. The intersection with the centered diagonal then reads **minus the signed trace**, not the point count or its parity.
- §1.3.2: two independent effects contribute one factor \(p^{-j/2}\) each: the size of a common quotient and the correlation of the two normalized changes. The manuscript combines these with the triangular window. A phase-only model retains the latter factor, not the former or its error bounds.
- §1.3.3, Theorem 15.1: the other inequality needs more than positivity. The rational-point extraction requires shared arithmetic tests and a Gram lower bound of \(200a\,\mathrm{diag}(R_i)\) for the constructed translations. A positive Gram on a formal direct sum of local charts does not certify these hypotheses. Indeed the exact local rank below grows with the prime bank even when the curve is kept fixed.

The starting readout is [Weil's marked tournament trace frame](https://github.com/eliottcassidy2000/math/blob/d2822661f036828a709b07d50782eeb5c469a84e/research/weil-paley-elliptic-traces-tight-frame-and-bsd-ledger.md). At an odd good prime with split cubic a signed three-arc product gives \(a_p\), and the recurrence determines the whole prime-power sequence. For other good primes this notebook only assumes the signed trace has been supplied.

## 1. Two ranks from the same marks

For \(p\) good write \(P_p(X)=X^2-a_pX+p\) with roots \(\alpha_p,\overline{\alpha_p}\). Put \(A_p(j)=\alpha_p^j+\overline{\alpha_p}^{\,j}\), including \(A_p(0)=2\). The negative intersection Gram of fiber-centered graphs \(\Gamma_i\), \(0\le i<n\), is
\[
   G_p(i,j)=p^{\min(i,j)}A_p(|i-j|)
   =2\Re(\alpha_p^i\overline{\alpha_p}^{\,j}).
\]
For \(i<j\) the raw intersection is the fixed-point count at \(j-i\), multiplied by \(p^i\): locally the graph difference is the \(p^i\)-th power of the separable fixed-point equation. Fiber subtraction removes \(p^i+p^j\). For \(i=j\), the graph has self-intersection zero by adjunction on the abelian surface; centering gives \(-2p^i\). This proves the formula also on the diagonal.

For a bank of \(k\) distinct good primes let \(G=\sum_p G_p\). Then \(\operatorname{rank}G=\min(n,2k)\). The factorization uses the real and imaginary parts of the Vandermonde columns \((\alpha_p^i)_i\) with weights \(\sqrt{2}\). After complexifying these are the columns at all \(2k\) roots. Different primes have different radii, and the two roots at any prime are distinct since \(a_p^2<4p\) (strict because \(p\) is prime). At \(n=2k\), the real conversion has determinant of modulus 1, so the exact Vandermonde determinant gives
\[
   \det G=\prod_p(4p-a_p^2)\prod_{p<q}\operatorname{Res}(P_p,P_q)^2 .
\]
This conclusion uses all marked overlaps \(i,j\), not merely their aggregate.

If each prime is first normalized by dividing entry \(ij\) by \(p^{(i+j)/2}\), the same Vandermonde proof applies at the unit phases \(\alpha_p/\sqrt p\). Distinct primes cannot have the same phase pair unless both traces are zero: equality of squared real parts would give \(qa_p^2=pa_q^2\), impossible for nonzero traces by the parity of the exponent of \(p\). Every zero trace instead contributes the same phase pair \(i,-i\). Thus the normalized sum has rank
\[
  \min\bigl(n,\ 2(\#\{p:a_p\ne0\}+\mathbf 1_{\exists\,p:a_p=0})\bigr).
\]
This is a precise form of the difference between a named register and a normalized phase register. Multiplying its summands by any strictly positive constants does not change the rank.

## 2. Exactly what an integral projector costs

The common polynomial register maps
\[
 \mathbb Z[X]/(\prod_p P_p)\longrightarrow\bigoplus_p\mathbb Z[X]/P_p.
\]
It is an isomorphism over \(\mathbb Q\). Its integral index is \(\prod_{p<q}|\operatorname{Res}(P_p,P_q)|\): add one monic factor at a time, using the exact difference-of-residues sequence with cokernel \(\mathbb Z[X]/(P,Q)\). The kernel statement uses that jointly divisible polynomials are divisible by \(PQ\) by rational coprimality and monic division. The size of each two-ideal quotient is the modulus of the determinant of multiplication by \(Q\) on \(\mathbb Z[X]/P\).

There is a sharper number than the index when the question is **isolate one named prime without changing the other outputs**. At the prime \(p\), reduce \(\prod_{q\ne p}P_q\) modulo \(P_p\) to \(dX+e\). The smallest positive integer output attainable at \(p\), with zero output at all other primes, is
\[
  M_p=\frac{|e^2+a_pde+pd^2|}{\gcd(d,e)} .
\]
Indeed vanishing at every other prime makes the original polynomial divisible by their monic product. In the basis \(1,X\), multiplication by \(dX+e\) on the remaining chart has matrix \(\left(\begin{smallmatrix}e&-pd\\d&e+a_pd\end{smallmatrix}\right)\). The solution for target \((M,0)\) is \(M(e+a_pd,-d)^t/(e^2+a_pde+pd^2)\), and the displayed denominator is sharp. Multiplying such a projector by \(X\) isolates the second basis vector at the same scale. Consequently the least scalar that lifts **every** tuple of local residues is the lcm of the \(M_p\). This is a calculation about the integral polynomial comparison lattice, not synthesis of rational points.

For two primes \(p,q\), take \(d=a_p-a_q,\ e=q-p\). The Smith factors of the comparison cokernel are \(g=\gcd(d,e)\) and \(|e^2+a_pde+pd^2|/g\). The first is the gcd of the entries of the multiplication matrix, and the product is its determinant magnitude. Thus the same finite model exhibits two kinds of memory: a real Gram that is positive definite and an integral seam potentially having two nontrivial factors.

## 3. Small calibrations and archive dictionary

For \(E:y^2=x(x-1)(x-3)\), direct signed counts give \(a_7=4,\ a_{11}=-4,\ a_{19}=4,\ a_{23}=a_{191}=0\).
- \(7,11\): \(d=8,e=4\), resultant \(592\), Smith factors \(4,148\), and four-mark determinant \(12\cdot28\cdot592^2\). The Paley inputs are literal tournaments at both primes.
- \(7,19\): the traces agree but the scales differ; \(d=0,e=12\), so there are two independent order-12 seam directions.
- \(23,191\): integral rank 4 at four marks but normalized rank 2. Equal supersingular phases do not make the two charts integrally interchangeable.

The [higher-order Newton gluing hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md) supplies the useful distinction between rational interpolation and integral denominators. Here the charts are quadratic, so a two-coordinate multiplication matrix replaces the scalar Newton slot. The [ordered Frobenius/Smith comparison](https://github.com/eliottcassidy2000/math/blob/13041aeb767cc6ba94ca051298017ed0a7da3b42/05-knowledge/results/kaczynski_habiro_pairwise_smith_blind_ordered_triple_20261211.md) illustrates the opposite failure mode: a Smith list can hide order. In the present commutative register the budget is exact because the labeled operators themselves have been kept. The Paley frame supplies the readout, not the common section space. The productive test for a genuinely arithmetic model is whether its allowed joint evaluations support the height-scaled extraction estimate, not whether a larger bank raises rank.
