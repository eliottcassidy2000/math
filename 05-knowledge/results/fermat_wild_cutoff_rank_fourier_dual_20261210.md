# A complementary-support transform for the wild-cutoff census

Let $q=p^f$ and $\mathcal L_S$ be the $\mathbf F_p$-space of maps $\mathbf F_q\to\mathbf F_q$ given by $\sum_{i\in S} a_i x^{p^i}$, where $S\subseteq\mathbf Z/f$. The [wild-break formula](fermat_frobenius_coefficient_support_exact_wild_depth_20261210.md) converts a break cutoff into an allowed support $S$. A cross pairing is nondegenerate precisely when the map is invertible. This note counts invertible maps for every support missing at most two offsets (including gapped allowed supports), gives a reduction for every other support, and generalizes the arithmetic-run count. These counts retain labeled pairings, not fields or lifts.

## 1. Fourier duality reads the missing support

For each $r\in\{0,\ldots,f\}$ set
$$F_f(r)=(-1)^r p^{f(f-1)/2}\prod_{i=1}^{f-r}(p^i-1).$$
Write $N(S)$ for the number of invertible maps in $\mathcal L_S$. Then
$$
N(S)=q^{-|S^c|}\sum_{B\in \mathcal L_{-S^c}} F_f(\operatorname{rank}_{\mathbf F_p} B).
$$

Here is a direct derivation. Pair endomorphisms by matrix trace $\operatorname{tr}(AB)\in\mathbf F_p$. The trace of the operator $a x^{p^i}$ vanishes for $i\ne0\bmod f$ and equals $\operatorname{Tr}_{\mathbf F_q/\mathbf F_p}(a)$ for $i=0$. To verify this after scalar extension to $\mathbf F_q$, decompose $\mathbf F_q\otimes_{\mathbf F_p}\mathbf F_q$ into the $f$ conjugate factors: multiplication is diagonal, and a nonidentity Frobenius shift permutes those factors with no fixed point. The nondegeneracy of the field trace now identifies $\mathcal L_S^\perp=\mathcal L_{-S^c}$. The additive-character formula for the indicator of $\mathcal L_S$ reduces the count to the Fourier transform of the invertible-matrix indicator.

For any nontrivial additive character $\chi$ of $\mathbf F_p$, use subspace Möbius inversion on $\ker A$:
$$
\sum_{A\ {\rm invertible}}\chi(\operatorname{tr}(AB))
=\sum_U(-1)^j p^{\binom j2}\sum_{A|_U=0}\chi(\operatorname{tr}(AB)),\quad j=\dim U.
$$
The inner sum equals $p^{f(f-j)}$ if $\operatorname{im}B\subseteq U$, and zero otherwise, as a basis with $U$ first shows. For $r=\operatorname{rank}B$ the resulting Gaussian-binomial sum is
$$
\sum_{j=r}^f {f-r\brack j-r}_p(-1)^j p^{\binom j2+f(f-j)}
=(-1)^r p^{\binom f2}\prod_{i=1}^{f-r}(p^i-1).
$$
For the last equality write $j=r+a$ and apply the finite binomial product with parameter $p$ and argument $-p^{-(f-r)}$. This proves the transform without assuming a rank distribution on the allowed support.

If one offset is missing, the complementary space contains zero and $q-1$ invertible monomials, giving $[F_f(0)+(q-1)F_f(f)]/q$. If two offsets are missing, with difference $s$, put $g=\gcd(f,s)$ and $Z=(q-1)^2/(p^g-1)$. The complementary binomial space has $Z$ nonzero singular maps of rank $f-g$ and $q^2-1-Z$ invertible maps. Indeed a nonzero kernel with both coefficients nonzero exists exactly when the negative ratio is a $(p^s-1)$st power; whenever one root exists, all roots form a one-dimensional space over $\mathbf F_{p^g}$. Thus
$$
N(S)=q^{-2}\left(F_f(0)+Z F_f(f-g)+(q^2-1-Z)F_f(f)\right).
$$
For $p=3,f=5$, every three-offset support, including nonconsecutive ones, has exactly $8{,}082{,}558$ invertible maps. The two-term argument on the allowed side and this missing-side formula together give all supports for $f\le5$.

## 2. Arithmetic runs in the Frobenius circle

For comparison with [Gabidulin's rank-metric spaces](https://www.mathnet.ru/php/archive.phtml?jrnid=ppi&option_lang=eng&paperid=967&wshow=paper), suppose $S=\{a,a+s,\ldots,a+(\ell-1)s\}\bmod f$ with distinct offsets. Put $g=\gcd(f,s)$, $P=p^g$ and $d=f/g$ (for a singleton take $s=1$). A Frobenius shift of the input preserves invertibility, so the maps are length-$\ell$ polynomials in $\sigma:x\mapsto x^{p^s}$ over $\mathbf F_q$, with fixed field $\mathbf F_P$. Then
$$
N(S)=\sum_{j=0}^d {d\brack j}_P(-1)^j P^{\binom j2}q^{\max(\ell-j,0)}.
$$
To see the exact Moore ranks, a nonzero polynomial in $\sigma$ of degree $b<d$ has kernel dimension at most $b$ over the fixed field. Induct on $b$: if $u$ is a nonzero root, replace $x$ by $uy$. The resulting coefficients sum to zero, so the operator factors on the right through $\sigma-1$, with quotient of degree $b-1$. The latter kernel contributes at most $b-1$ dimensions and $\ker(\sigma-1)$ has dimension one. It follows that prescribing a zero on a $j$-dimensional fixed-field subspace imposes $\min(j,\ell)$ independent coefficient constraints. Möbius inversion over that subspace lattice proves the formula. This generalizes the consecutive-interval and two-offset tests derived independently by [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796938759664359). The complementary-support transform is distinct: it handles some gapped supports that are not arithmetic runs.

The count at a particular wild break is the difference of the cumulative counts before and after its offset enters. The still-open inputs for the transform are rank distributions when both supports are more complicated. All ramification interpretations here use the auxiliary two-pole formal model.
