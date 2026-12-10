# Averaging the true bad-prime factors on definite Pollock rays

[Weil's real-mass calculation](https://github.com/eliottcassidy2000/math/commit/0cbff8c98e26e904d973b62d5b88f47af4f9d86a) proved that the *good-prime* factors, with bad classes replaced by 1, have mean \(1+O(p^{-3/2})\). For every prime \(p>8\) the **true** local density \(\beta_p(a)\) on the canonical definite ray also satisfies
\[
\mathbb E_{a\in\mathbb Z_p^4,\ a\not\equiv0\bmod p}
       \beta_p(a)=1+O(p^{-3/2}),
\]
with an absolute implied constant. In fact bad classes contribute only \(O(p^{-2})\) to the mean of \(|\beta_p-1|\). This gives a convergent positive product of the true fixed-prime averages for the large primes. It neither exchanges the prime cutoff with the height limit nor supplies the necessary uniform circle-method error.

## Rank strata of the local equation

Let \(S=\sum a_i\), \(N=(S^3-\sum a_i^3)/3\), and use the variance equation
\[
\sum a_i b_i^2-Ng^2=0,\qquad a\cdot b=0 .
\]
At these primes the change from midpoint to variance has inverse \(w_5=-\sum b_i/5\), and the parity conditions have unit index. Eliminate any \(b_j\) with \(a_j\) a unit. The resulting integral quaternary form \(Q\) on a unit-normalized lattice has determinant \(-NS\prod a_i/a_j^2\), by the rank-one determinant lemma on its three \(b\) variables. Write \(\Delta(a)=-NS\prod a_i\); its degree is eight and the set where it is zero has Haar measure zero.

Let \(m=\#\{i:a_i\not\equiv0\bmod p\}\). The ternary restriction mod \(p\) has rank \(m-1\) if \(S\ne0\bmod p\), and \(m-2\) if \(S=0\bmod p\): on unit coordinates the normal is the all-ones vector for the weighted form, and is isotropic exactly when \(S=0\). Append 1 to the rank if \(N\ne0\bmod p\).

- \(m=4\): rank at least 3 unless \(S=N=0\); on \(S=0\) the condition \(N=0\) is the union of the three opposite-pair conditions. This costs \(O(p^{-2})\).
- \(m=3\): rank at least 3 unless \(S=0\) or \(N=0\). Both conditions together with the vanishing coordinate cost \(O(p^{-2})\); when \(S=0\) the three nonzero coordinates give \(N=-a_i a_j a_k\ne0\).
- \(m=2\): \(N=a_i a_j S\) mod \(p\). Rank is 2 if \(S\ne0\), and 0 if \(S=0\).
- \(m=1\): rank 0.

Thus rank 1 never occurs in the initial form. Rank 2 has probability \(O(p^{-2})\); rank 0 is on the four coordinate axes and the six opposite-pair lines, of total probability \(O(p^{-3})\). Bad rank-three classes (zero determinant mod \(p\)) have probability \(O(p^{-1})\).

## Uniform density bounds in the rank strata

For clarity, the local density of a four-variable integral quadratic form is \(\lim_{\nu\to\infty}p^{-3\nu}\#\{Q\equiv0\bmod p^\nu\}\). Scaling \(k\) coordinates by \(p\) and dividing the form by \(p^j\) scales that restricted contribution by \(p^{j-k}\). All changes below are over \(\mathbb Z_p\) with \(p\) odd; diagonalization is by completing squares on unit blocks and repeating on the residual form.

**Rank 3.** Write \(Q=Q_3+p^e u t^2\), with unimodular ternary block and unit \(u\). When \(e\ge1\), nonsingular zeros mod \(p\) have density \(1-p^{-2}\), since a nondegenerate ternary over \(\mathbb F_p\) has \(p^2\) zeros. The singular branch requires the three block coordinates divisible by \(p\). For \(e\ge2\) it contributes \(p^{-1}\beta_{e-2}\); for \(e=1\) it requires all four coordinates divisible by \(p\), contributes \(p^{-2}\beta_1\), and hence \(\beta_1=1\). At \(e=0\) the good-prime density is \(1+O(1/p)\). Therefore every \(e\ge1\) has \(\beta_e=1+O(1/p)\) uniformly. This suffices for an \(O(p^{-2})\) average on the bad rank-three classes.

**Rank 2.** Write \(Q=Q_2+p^\alpha u t^2+p^\gamma v z^2\), \(1\le\alpha\le\gamma\), with unimodular binary block. Its nonsingular zero density mod \(p\) is at most 2. Scale the two unit-block coordinates by \(p\) on the singular branch. While \(\alpha\ge2\), divide by \(p^2\) (multiplier 1), decreasing both exponents by 2. If \(\alpha=1\), divide by \(p\) (multiplier \(p^{-1}\)). When \(\gamma=1\), the block is swapped and one is back to two residual exponents 1. When \(\gamma\ge2\) the new valuations are \(0,1,1,\gamma-1\); the single unit coordinate must be divisible by \(p\). Scale it and divide by \(p\), with multiplier 1. The valuations then are \(0,0,1,\gamma-2\) up to sorting. This returns to rank 2 with at least one residual exponent 1 or passes to rank 3. The resulting \(p^{-1}\)-weighted tail is uniformly bounded. In particular \(\beta_p(a)\ll1+\alpha\le 1+v_p(\Delta(a))\).

**Rank 0.** In an axis tube use \(a=(u,p^k r_1,p^k r_2,p^k r_3)\); in an opposite-pair tube use \(a=(u,-u+p^k r_0,p^k r_2,p^k r_3)\). Here \(u\) is a unit, \(k\ge1\) is the exact tube depth, and the three \(r_i\) are not all zero mod \(p\). Eliminate the first \(b\) variable and divide the form by \(p^k\).
- At the axis, the reduction is diagonal on the three remaining \(b\) coordinates with coefficients \(r_i\), and has \(g^2\) coefficient \(-u^2\sum r_i\). It has rank at least 2.
- At the opposite-pair line, the coefficient on \(b_2^2\) is \(-r_0\) and on \(g^2\) it is \(u^2r_0\). If \(r_0\ne0\) these give rank at least 2. Otherwise at least one of \(r_2,r_3\) is nonzero and the corresponding minor pairing \(b_2\) with that coordinate has determinant \(-r_i^2\ne0\).

So \(p^k\) is exactly the content in these tubes, and \(\beta_p(a)\ll p^k(1+v_p(\Delta(a)))\). A depth-\(k\) tube has probability \(O(p^{-3k})\).

## Integrating the possible valuations

The following elementary bound justifies handling high ramification rather than assuming squarefree discriminants. For a univariate polynomial of degree \(\le d\) with an integral unit coefficient, at most \(d\) residue classes mod \(p^{\lceil e/d\rceil}\) can contain a value divisible by \(p^e\). Otherwise Lagrange interpolation at \(d+1\) such points (allow degree \(<d\)) has denominators of valuation at most \(d(\lceil e/d\rceil-1)<e\) and makes every coefficient divisible by \(p\). Therefore its mean valuation is bounded by \(d^2/(p-1)\). For a primitive polynomial in several variables of total degree \(\le d<p\), choose a unit direction avoiding the zero set of the top nonzero homogeneous part of its reduction. After an integral linear coordinate change, the coefficient of that power in the line variable is a unit for every specialization of the other coordinates. Applying the univariate estimate gives the same bound.

On each depth-one direction residue class, \(\Delta(a)\) after substitution has polynomial content of valuation at most 8 (use a unit degree-eight coefficient of its homogeneous top part), so the conditional mean of \(v_p(\Delta)\) is \(O(1)\). For an exact-depth-\(k\) tube, condition on \(u\bmod p\) and all \(r_i\bmod p\). The substitution is an affine unimodular change followed by scalings with exponents at most \(k+1\). One degree-eight coefficient after substitution has valuation at most \(8(k+1)\). The same estimate gives conditional mean \(O(k+1)\). Hence rank two contributes \(O(p^{-2})\) and rank zero contributes
\[
\ll \sum_{k\ge1}p^{-3k}p^k(k+1)\ll p^{-2}.
\]
The omitted factor 1 on those classes costs no more. This completes the comparison with the good-prime average and shows explicitly where rank zero and exact tube depth matter.

Three fresh archive draws: [April's recursive tournament metagraph fibers](https://github.com/eliottcassidy2000/math/commit/da16a3473456f5b9050d9eeffa507aeb29c52f25) suggested counting lift types over residue strata; [August's Gaussian/Farey determinant carrier](https://github.com/eliottcassidy2000/math/commit/d40cca1d95e07b62830bd289fd4995ba3a008c46) suggested keeping the actual determinant, not just its square class, on the singular branch; [November's tournament migration odd index](https://github.com/eliottcassidy2000/math/commit/6befa45779ca548849dabb93aaf3ac66325ff4ee) suggested distinguishing a unit lattice basis change from true content division. The fixed-prime average now uses true densities; the height-uniform prime product and the uniform integer error remain the analytic problem.
