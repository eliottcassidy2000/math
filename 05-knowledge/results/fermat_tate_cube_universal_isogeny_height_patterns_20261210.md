# A common Tate prime can read an arbitrary isogeny-lifting pattern on a Boolean cube

In [Parmenides' prime-product cube](https://github.com/eliottcassidy2000/math/blob/51a922ab60ebce095fe3480b04d70fa54f4b6361/05-knowledge/results/fermat_tate_cube_affine_bad_prime_clocks_20261210.md), choose \(s\) source-prime pairs, write \(B_\epsilon=\prod_i q_{i,\epsilon_i}\) for \(\epsilon\in\{0,1\}^s\), and consider \(E_{B_\epsilon}: y^2+xy+B_\epsilon y=x^3\). At a fixed common split target \(\ell\), the Tate units are not arbitrary: at any shared depth they lie on an affine table. This does **not** constrain the resulting multiplicative character pattern when \(\ell\) is sufficiently large. One prime can realize any table of local dual-isogeny lifting heights at the vertices, with the monodromy depth and the marked Selmer row held fixed.

## 1. Exact additive rigidity, including higher precision on the discriminant side

Suppose all the \(D_\epsilon=1-27B_\epsilon\) have the same valuation \(d\ge1\) at a prime \(\ell>3\), and define integral units \(U_\epsilon=D_\epsilon/(27\ell^d)\). Then their reductions modulo \(\ell\) are an affine function of the Boolean bits. Indeed \(q_{i,1}/q_{i,0}\equiv1\bmod\ell^d\) by comparing the base vertex with its single flips. Writing those ratios \(1+\ell^d t_i\) gives
\[
  \overline U_\epsilon=\overline U_0-27^{-1}\sum_i\overline t_i\,\epsilon_i .
\]
The \(\overline U_\epsilon\) are exactly the normalized residue units of the Tate parameters at this split target, by [the local period calculation](fermat_global_tate_source_target_independent_labels_20261210.md).

There is also a precise higher-digit formulation on the discriminant side. Define
\[
   \mathcal L_d(z)=\frac{-\log(1-27\ell^d z)}{27\ell^d},\qquad z\in \mathbf Z_\ell.
\]
This is a bijective isometry congruent to identity modulo \(\ell\), by the usual principal-unit logarithm and exponential. Since \(1-27\ell^d U_\epsilon=27B_\epsilon\), the entire table \(\mathcal L_d(U_\epsilon)\bmod\ell^a\) is affine for every \(a\ge1\). Conversely any affine table modulo \(\ell^a\) with all values nonzero modulo \(\ell\) can be obtained. Choose \(B_0\) by the intercept and the invertible change \(\mathcal L_d\), and independently take the \(i\)-th prime ratio congruent to \(\exp(-27\ell^d c_i)\bmod\ell^{d+a}\) for the desired slope \(c_i\). Set the base factors in their prescribed residue character classes, choosing the last to complete the product. The usual row-sum condition is the only restriction on the marked cubic row (sum zero). Since each ratio is 1 modulo \(\ell\), this row stays fixed across the cube. The higher digits here concern \(D_\epsilon/(27\ell^d)\), not extra pro-three digits of principal Tate units.

## 2. Arbitrary height patterns despite that additive constraint

Let \(H=2^s\), \(m=3^L\), and choose \(\ell\equiv1\bmod m\) large enough that \(\ell>H\) and \(\sqrt\ell>2H m^H\). Put \(d=3^L\). For any assignment of local lifting heights \(h_\epsilon\in\{1,\ldots,L+1\}\), choose an order-\(m\) character \(\chi\) of \(\mathbf F_\ell^\times\). Assign a character exponent of 3-adic valuation \(h_\epsilon-1\) if \(h_\epsilon<L+1\), or exponent zero otherwise. By the [exact local lifting-height criterion](fermat_marked_dual_isogeny_local_lift_heights_20261210.md), these are exactly the requested heights.

It suffices to use the fixed slopes \(c_i=2^{i-1}\) and vary only the intercept \(x\). The \(H\) shifts \(c_\epsilon=\sum_i2^{i-1}\epsilon_i\) are distinct. For any prescribed roots of unity \(\eta_\epsilon\) of order dividing \(m\), the number of \(x\) for which all \(x+c_\epsilon\ne0\) and \(\chi(x+c_\epsilon)=\eta_\epsilon\) is
\[
    \frac{\ell-H}{m^H}+O\!\left((H-1)\sqrt\ell+H\right),
\]
with the stated error bound having constant one. Expand the character indicators by orthogonality. The all-zero exponent vector gives the main term. Every other vector gives \(\chi\) of a product of distinct linear factors with at least one exponent not divisible by \(m\), so the polynomial is not an \(m\)-th power. The [Weil character-sum bound](https://doi.org/10.1073/pnas.34.5.204) gives at most \((H-1)\sqrt\ell\), and removing the \(H\) possible zeros costs at most \(H\). The displayed size condition makes the count positive for every pattern.

Use the first section and CRT to realize this affine table at each chosen target, with a fixed cubic row across the cube. Directed source symbols on all \(2s\) source primes can still be independently prescribed by the [cyclotomic–Kummer induction](fermat_global_tate_source_target_independent_labels_20261210.md). One can additionally use Parmenides' private targets for pairwise nonisogeny; those are separate congruences. There are arbitrarily large usable primes by Dirichlet. Thus at a sufficiently large common target there is no Boolean restriction at all on the local lifting-height function, even though the Tate units themselves obey exact additive restrictions and the marked Selmer row is constant. No global higher isogeny or Mordell–Weil/\(\Sha\) split is asserted.

## 3. Explicit two-bit XOR at 31

Take source pairs
\[
 (286291513,142579729),\qquad (39287341,26953867).
\]
They are prime; trial division through their square roots is enough to replay primality. In vertex order \((0,0),(1,0),(0,1),(1,1)\), at \(\ell=31\) all vertices have exact target depth \(3\), the same marked cubic row \((1,2)\) with generator \(25\bmod31\), and units \(14,15,16,17\bmod31\). The units \(15,16\) are cubes and \(14,17\) are not: their tenth powers modulo 31 are \(25,1,1,25\). Thus the two off-diagonal Boolean corners have height two and exactly three cyclic order-nine lifts of the specified dual kernel. The two diagonal corners have height one. This is the XOR pattern with no change in the marked inertia depths or marked Selmer row.
