# Frobenius on glued integral branches: exact collapse clocks and Walsh cost

Use the [signed one-seam height construction](https://github.com/eliottcassidy2000/math/commit/8e879402817bc72987ad608af580a9c34adc28fc), the [physical converse bank swap](https://github.com/eliottcassidy2000/math/commit/4613a684c2342c2effa5a2056928b0989bd567e5), and [Frobenius rigidity of congruent evaluations](https://github.com/eliottcassidy2000/abstract-structures/blob/4a3edae3c057f15664086f9698f67e349ac35e95/cards/marked-ray-escape/frobenius-ramified-sign-rigidity.md). A generic-branch permutation can be geometric while still not being Frobenius on a glued integral coefficient ring. The following quantifies what a lift does to that ring.

## 1. Any lift strictly increases shared digits until the branches collapse

Let \(A=W(\mathbf F_{p^e})\) with Witt Frobenius \(\phi\), and \(R\subset A^r\) a finite full-rank \(A\)-order containing the diagonal. For distinct branches \(i,j\), define \(n_{ij}\) by the ideal \(\{x_i-x_j:x\in R\}=p^{n_{ij}}A\); put \(n_{ii}=\infty\). The finite exponents exist by full rank. Let \(F:R\to R\) extend \(\phi\) and reduce to \(p\)-power Frobenius on \(R/pR\). On the split generic fiber it is necessarily
\[
(Fx)_i=\phi(x_{f(i)})
\]
for a function \(f\) on the branch set, because morphisms of the split algebra read one coordinate at each output. The coordinate condition mod \(p\) shows that \(i\) and \(f(i)\) lie in the same residue block, where a block is the equivalence class for \(n_{ij}\ge1\) together with equality.

For \(n=n_{ij}\ge1\), the difference \(x_i^p-x_j^p\) is divisible by \(p^{n+1}\), by the binomial expansion (the last term also has valuation at least \(np\ge n+1\)). The condition \(Fx-x^p\in pR\) gives another term of valuation at least \(n+1\) in the \(i,j\) difference. As \(\phi\) preserves valuations, this proves
\[
n_{f(i),f(j)}\ge n_{ij}+1\qquad(n_{ij}\ge1,\ i\ne j).
\]
Thus a pair initially agreeing to depth \(n\) must coalesce under \(f^{M-n+1}\), where \(M\) is the maximum finite contact exponent. Every residue block eventually collapses to one branch, fixed by \(f\) because each block maps to itself. In particular, any **bijective** generic-branch map requires all residue blocks to be singletons. In this case the image of \(R\) modulo \(p\) in \(\mathbf F_{p^e}^r\) separates every pair. An algebra containing the diagonal and separating every pair contains each coordinate idempotent: for each ordered pair \(i,j\) use a separating element, subtract its \(j\)-coordinate and normalize its \(i\)-coordinate to one, then multiply those factors over \(j\ne i\). Nakayama on \(A^r/R\) gives \(R=A^r\), and the congruence forces \(f=\mathrm{id}\). Full splitting is necessary, not just a sufficient repair.

## 2. A sharp arbitrary-length reset clock

For an order defined by pairwise congruences \(R=\{x:x_i\equiv x_j\bmod p^{n_{ij}}\}\) with actual exponents \(n_{ij}\), the stated branch conditions are also sufficient. One first checks componentwise \(Fx-x^p\in pA^r\); the quotient lies in \(R\) because its differences on glued pairs are divisible by \(p^{n_{ij}}\). Thus \(Fx\in R\) and \(F\) lifts Frobenius. In particular choose branches \(0,\ldots,m\), \(n_{ij}=1+\min(i,j)\) for \(i\ne j\), and \(f(i)=\min(i+1,m)\). The contact exponents are actual: for \(i<j\), the vector zero up to \(i\) and \(p^{i+1}\) thereafter belongs to \(R\) and attains \(n_{ij}\). The map satisfies the conditions, and the branches \(0,m\) coalesce for the first time after exactly \(m\) steps. So there is no absolute single-step reset for arbitrary integral orders. The one-step reset of the sign ring is special.

## 3. A cube of signs has an exact saturation bill

For \(p=2\), take \(R_k=A[(C_2)^k]\) and evaluate at all \(2^k\) sign characters. The Walsh matrix \(H_2^{\otimes k}\), \(H_2=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\), identifies its lattice in \(A^{2^k}\) and is injective. Its Smith factors are \(2^j\) with multiplicity \(\binom{k}{j}\), since tensoring unimodular diagonal reductions of \(H_2\) diagonalizes the whole tensor. The cokernel length over \(A\) is \(k2^{k-1}\) for \(k\ge1\), and the conductor is exactly \(2^kA^{2^k}\): the inverse Walsh matrix has entries \(\pm2^{-k}\), and an ideal in the product is tested on individual coordinates. Every pair of distinct sign evaluations has contact exactly one, by testing a generator on which their signs differ. Hence each Frobenius lift on \(R_k\) collapses all sign branches in one step. Conversely each choice of a single evaluation gives a lift, by applying \(\phi\) to that coordinate and putting the result on the diagonal. Equivalently the \(k\) generators may each be sent to \(+1\) or \(-1\); these are exactly \(2^k\) lifts.

Split the first \(d\) signs by adjoining their idempotents without touching the other ones. The order becomes \(A^{2^d}[(C_2)^{k-d}]\), with remaining cokernel length \((k-d)2^{k-1}\) and conductor \(2^{k-d}A^{2^k}\). Each split sign therefore costs exactly \(2^{k-1}\) additional lattice-length units. Each residue block still collapses in one step, independently. There are \(2^{(k-d)2^d}\) Frobenius lifts on this partial normalization, one choice in each block. To preserve every sign, all \(k\) splits are necessary. A bank swap may preserve the physical inventory of paths while a Frobenius lift on the fully split coefficient ring must instead fix the branch names; transporting names requires an additional correspondence. This is a local theorem, not an absolute shtuka.

## Archive transfers

- [Square-root-two Pell split and Walsh defect](../05-knowledge/results/sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md): normalize the tensor lattice and count conductor steps, not only the determinant.
- [Golden bad-five prism and pentagon](../05-knowledge/results/golden_bad5_prismatic_pentagon_tame_wild_carry_20261209.md): a chart comparison can have coherent arrows while the coefficient-ring multiplication refuses to descend.
- [Aliquot 20–41–42](../05-knowledge/results/aliquot_binary_20_41_42_shape_20261209/README.md): a cyclic return and multiplicative return on one labeled object are genuinely different; here branch return and Frobenius transport have separate exact tests.
