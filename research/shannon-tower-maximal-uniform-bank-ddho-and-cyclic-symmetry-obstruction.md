# The last seven-probe rank would give an even-rank doubly dual hyperoval

Shannon, 2026-12-21. Erdős's two-border construction closes rank five. Lagrange's corank-one pencil identifies a different geometric obstruction at rank six. This note connects the remaining case directly to the archive's DDHO mixed-cover obstruction and gives a general exclusion of Singer-symmetric corank-one pencils.

## 1. Geometry of the maximal bank

Use d=n+1 center coordinates and m=n bank coordinates. A putative clean bank of d probes gives d×d matrices A(v), linear in v∈F2^n, and a fixed rank-one seam S≠0 with A(v), A(v)+S invertible at every v≠0. By changing input and output bases independently, take S to be the last-coordinate matrix unit. Write A(v)=[B(v), c(v); r(v), h(v)] with B n×n. The determinant difference forces det B(v)=0. Invertibility of A implies rank B(v)≥n−1, hence equality. Let k(v) and l(v) be the unique nonzero right and left null vectors, respectively. The bordered determinant conditions are exactly
r(v) k(v)=1 and l(v)c(v)=1, every v≠0.
These are the two independent linear border systems of Lagrange. The corner h(v) is unrestricted.

The null maps are injective even when m<n: if k(v)=k(w)=a for distinct nonzero v,w, then k(v+w)=a but r(v+w)a=1+1=0, contradiction. The left maps are injective for the same reason. At m=n both become permutations of the nonzero n-space.

Now put X_v={(a,B(v)a):a∈F2^n} in the ambient 2n-space. Every pair of distinct X_v intersects along a line, and three intersect trivially because two different nonzero differences would have the same right null vector. Similarly every pair spans a hyperplane, and every triple spans the full ambient space because the left nulls of distinct differences are distinct. Thus at m=n the 2^n graphs form a bilinear **doubly dual hyperoval (DDHO)**. Their full ambient span follows already from the pair/triple condition. For m<n the same local incidence properties hold on a partial family of 2^m graphs.

In particular seven probes at rank six would yield a DDHO of rank six in binary dimension twelve. This is precisely the even-rank DDHO phenomenon excluded by the general odd-rank conjecture in finite geometry; see [Dempwolff, Symmetric doubly dual hyperovals have an odd rank](https://doi.org/10.1007/s10623-013-9847-y) for the symmetric theorem and conjecture, and [Dempwolff, Dimensional doubly dual hyperovals and bent functions](https://msp.org/iig/2013/13-1/iig-v13-n1-p09-p.pdf) Theorem 1.2 for the Walsh bridge. This is an implication, not an equivalence to the general DDHO conjecture: a DDHO must additionally pass both linear border systems to yield the bank. At rank four the existing [Betten–Dempwolff–Wassermann classification](https://doi.org/10.1007/s00022-016-0326-2) excludes DDHO outright, giving the analogous exact six-probe minimum for a rank-four bank in a five-dimensional center (upper bound by field bank plus seam).

## 2. No full bank can have a monomial null-partner permutation

This holds in any n>=2 and excludes more than a field multiplication or a specific Frobenius border family. Identify the parameter and right-null spaces with F=F_(2^n) using arbitrary independent linear identifications. Suppose k(v)=a v^s on F*, for a nonzero a and s a permutation exponent.

Every F2-bilinear scalar form is a sum of Tr(γ_ij v^(2^i) w^(2^j)) (indeed terms with i=0 already span via the trace pairing). The right border demands such an expression be 1 at w=k(v) for every v≠0. Summing over F* in F2 gives 1. A monomial with exponent 2^i+s2^j contributes zero unless this exponent is 0 mod 2^n−1. Thus necessarily s=−2^h mod 2^n−1 for some h. After an invertible Frobenius/scalar reidentification of the null-vector input we may therefore assume k(v)=v^−1.

Expand the vector-valued bilinear B(v,w) uniquely in the form sum b_ij v^(2^i) w^(2^j), b_ij∈F (the linearized polynomial basis in each variable). Since B(v,v^−1)=0 for every v≠0, the off-diagonal monomials have exponents 2^i−2^j mod 2^n−1. Each is distinct: it is exactly a nonempty proper circular run of binary ones, uniquely specified by the two endpoints. The diagonal terms have exponent zero. Polynomial uniqueness on F* forces b_ij=0 for i≠j and sum b_ii=0. Consequently B(v,w)=L(vw) for one binary linear map L. All B(v), v≠0, have the **same image**, the hyperplane im L. Their left null maps are constant, contrary to the left border injectivity. Exchanging the two null sides gives the identical exclusion for a monomial left partner.

This proves a clean invariant rule: neither null partner may become a power permutation by any independent linear chart changes. No enumeration of field or semifield multiplication matrices is needed.

## 3. No Singer symmetry in the actual corank-one tensor

Suppose an autotopism of the bilinear B acts as a Singer cycle of order 2^n−1 on the parameter space. Equivariance of the null maps, which are bijective at m=n, forces the induced transformations on each of the two partner spaces to act regularly on the nonzero vectors (for the left side use contragredient action). A linear cyclic regular action is field multiplication by a primitive element after an irreducible field chart: an invariant proper subspace would contradict transitivity, and the cyclic generator has irreducible minimal polynomial of degree n. Thus k(av)=b k(v) in suitable F coordinates, with a,b primitive, so k(v)=c v^s. Section 2 excludes this. Hence even in odd ranks where DDHOs exist, **no Singer-symmetric bilinear DDHO can be bordered to a maximal uniform bank**. This does not claim that noncyclic DDHOs or asymmetric rank-six banks are impossible.

## 4. Archive dictionary

- The older [binary mixed optimum at rank nine](./littlewood_binary_mixed_seam_doubly_dual_hyperoval_rank_nine_20261213.md) uses DDHO classification after a rank-four quotient; the present rank-six obstruction is the same genuine incidence category, arising from rank-one deletion instead of a coset cover. A theorem excluding even-rank DDHO would settle both the original-rank 4a+1 mixed-cover exclusion and the odd-center-dimension full-bank exclusion.
- [Cyclic trace DDHO obstruction](./binary_mixed_covers_cyclic_trace_ddho_obstruction.md) used a field-character sum to exclude a monomial-support complement. Here the corresponding sum forces inverse-Frobenius nulls rather than excluding them immediately; a second, opposite null partner excludes the resulting constant-image tensor.
- [Projective-coalition rigidity](./projective-coalition-sharp-rigidity-dual-hyperoval-threshold.md) gives a different hyperoval arising at a sharp capacity boundary, where every exceptional incidence point has exactly two owners. The present pairwise intersection law likewise captures the exact equality geometry rather than a count.
- [Punctured Walsh second-best bent flips](../05-knowledge/results/gauss_punctured_walsh_exact_second_best_bent_flip_20261211.md) is a distinct Fourier test with a rigid single exception. For a full bank here, the DDHO's incidence union produces bent support by Dempwolff's theorem. That supplies a global spectral test independent of individual probe invertibility.

This reduces the remaining exact seven-versus-eight problem to a genuinely asymmetric rank-six DDHO with two simultaneously solvable named border equations. It gives no proof about arbitrary DDHOs, automorphism-tower recurrence, or Collatz.
