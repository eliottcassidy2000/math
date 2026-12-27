# The remaining affine chart needs at least five Fano characters

**PROVED conditional on a degree-57 Moore graph, with a FINITE-EXACT exclusion.** On the single chart left by [the semilinear calculation](DIGITS.md#boundary-and-reproduction), every obstruction to $7$ interpolation is a combination of seven pairs of explicit functions. A nonzero obstruction must use **at least five** of those pairs. Thus one may prescribe all 224 values up to six corrections, with the three character positions of the corrections chosen in advance, arbitrarily.

## The seven positions

Write $x,y,z$ for the three normalized matchings numbered $(0,15,51)$ as in [the encoding](DIGITS.md#exact-search-and-its-scope). Put $n_j=y^jxy^{-j}$ for $j\bmod7$. Then
$$
 V=\{1,n_0,\dots,n_6\}\simeq C_2^3,\qquad
 \langle x,y,z\rangle=V\rtimes\langle y\rangle,\qquad z=n_3y^5.
$$
The checker verifies these equations by matrix products. Each branch is labeled by $ny^k$ with $n\in V$ using the regular right action. The seven characters are
$$
 \chi_s(1)=1,\qquad
 \chi_s(n_j)=\begin{cases}1&j+s\in\{0,1,3\}\pmod7,\\-1&\text{otherwise}.\end{cases}
$$
Their positive nonidentity triples are exactly the Fano lines. Set
$$
 U=\begin{pmatrix}
 1&0&0&1&-1&-1&0\\
 -18&0&-1&1&-1&0&-1\\
 1&0&1&-18&0&-1&1\\
 9&0&0&9&9&9&0
 \end{pmatrix},\qquad
 W=\begin{pmatrix}
 0&1&4&-4&4&0&-4\\
 0&-4&4&-4&0&-4&0\\
 0&-4&0&1&4&4&-4\\
 0&0&35&35&35&0&-35
 \end{pmatrix}.
$$
Use zero-based indices. The full internal kernel of $D+8I$ modulo 71 consists of
$$
 f(i,ny^k)=\sum_{s\bmod7}\chi_s(n)\big(A_s U_{i,k+s}+B_s W_{i,k+s}\big). \tag{1}
$$
Indeed all fourteen columns satisfy the equation by substitution. They are independent by character orthogonality and the first two entries of row zero, and the internal nullity is 14. Simultaneous left multiplication by $y$ rotates the characters and shifts the column label $k$ by one, which preserves the internal tests. No symmetry on exterior vertices is assumed.

In these coordinates the necessary lifted quadratic from [the interpolation proof](DIGITS.md#interpolation-on-the-four-branches) is
$$
 Q(f)=\sum_s(12A_s^2+94A_sB_s+50B_s^2)=0.
$$
This follows by substituting the fourteen integer columns, as checked directly. Each two-dimensional block is anisotropic over $\mathbb F_{71}$. In particular a single active character cannot suffice.

## Searching four positions

Left multiplication by $V$ preserves the six pair lists. In each fourth moment difference between complementary lists, every surviving monomial must therefore have trivial product of characters, with repetition. A product of degree four can use one position four times, two positions twice each, or a set of four distinct characters whose product is trivial. Such four-sets are precisely complements of Fano lines in the character plane. The search allows the all-distinct term in every case and computes its coefficient.

Rotation and adding zero positions place any nonempty support of size at most four in one of the five four-sets in the table below, with position zero active. The checker tests this coverage directly. Within each four-set use local indices $0,1,2,3$. Parameterize each amplitude pair by $r_i e_i$ where
$$
 e_i\in\{(1,s):s\in\mathbb F_{71}\}\cup\{(0,1)\}.
$$
Set $r_0=1$ by projective scaling and use direction $(1,0)$ at an inactive position. Write $y_i=r_i^2$ and $q_i$ for the quadratic block on $e_i$, so $q_i\ne0$. Then
$$
 y_0=1,\qquad y_3=-(q_0+q_1y_1+q_2y_2)/q_3.
$$

For each complementary pairing, let $L_i$ be the sum on a pair of the two entries of (1) using only the direction $e_i$ in its position. Let $\Delta$ denote the sum over the first exterior list minus the sum over the complementary list. The fourth moment difference is
$$
 \sum_i\Delta(L_i^4)y_i^2
 +6\sum_{i<j}\Delta(L_i^2L_j^2)y_iy_j
 +24\Delta(L_0L_1L_2L_3)\,r_1r_2r_3. \tag{2}
$$
Form a linear combination of the first two equations removing the last term. If the first equation already has no such term use it alone. After substituting $y_3$, each nonzero square $y_1$ and the admissible zero case give a polynomial of degree at most two in $y_2$. The checker takes all roots, including every square if this polynomial vanishes identically, requires that $y_2,y_3$ be valid squares, and checks all three equations (2) for the two possible signs of the last term. It then tests every consistent choice of signs against the three full integer histograms.

| Character positions | Projective candidates after (2) | All histograms |
|---|---:|---:|
| 0123 | 363348 | 0 |
| 0124 | 360816 | 0 |
| 0125 | 363320 | 0 |
| 0134 | 363328 | 0 |
| 0135 | 363348 | 0 |

These counts may repeat vectors between different four-sets when the support is smaller. Each test uses the six exterior pair lists computed from the local chart alone.

## Exact consequences on the unresolved chart

Let $K$ be the subspace of (1) satisfying the exterior equations. By the restriction argument, $K$ annihilates precisely the extendible prescriptions under the ordinary dot product. For any three positions $S$ the projection of $K$ onto their six coefficients is injective by the four-position exclusion. In particular $\dim K\le6$.

There is an explicit choice of six correction vectors. In branch zero, for each $s\in S$, use $\chi_s(n)/8$ on the eight slots $ny^{-s}$ and zero elsewhere, and similarly on the eight slots $ny^{1-s}$. By character orthogonality and the first two entries in row zero of $U,W$, these pair against $f$ as $A_s,B_s$ respectively. They therefore span the full dual of $K$ after restriction. Adding a suitable combination of those six vectors to any prescription makes it extendible. All corrections can be confined to one branch.

A stronger coordinate conclusion uses a four-by-four Hadamard matrix. **Any prescription on the 213 leaves outside the following eleven slots extends to a $7$ eigenfunction.** Leave free the seven slots $1,n_0,\ldots,n_5$ of branch zero and the four slots $1,n_1,n_2,n_4$ of branch one, all with $k=0$. The number of extensions from the other 213 slots is exactly $71^{1516}$.

Indeed an obstruction on those 213 leaves would vanish on the eleven omitted slots. On the first octet its sum is zero by (1), so it vanishes on the whole octet. This gives $U_{0,s}A_s+W_{0,s}B_s=0$ for every $s$. The row-one coefficients at $s=0,1,3$ are proportional to their row-zero counterparts. The four remaining characters restricted to the four specified branch-one positions form the matrix
$$
 \begin{pmatrix}
 1&1&-1&-1\\
 1&-1&-1&1\\
 1&-1&1&-1\\
 1&1&1&1
 \end{pmatrix}
$$
in order $2,4,5,6$. Its rows are orthogonal of squared norm four, so vanishing on those positions kills each corresponding row-one coefficient. The determinants of the two coefficient rows at those four indices are $4,4,4,-4$. Thus all four pairs vanish. At most three positions remain active, which is impossible. The count is $71^{1729-213}$.

One further consequence is independent of the dimension bound. For any $h\ne1$ in $V$, the induced involution on the seven characters has three positive and four negative signs. Thus $K\cap hK=0$. Otherwise a nonzero $f$ and its translate $hf$ would both lie in $K$, and one of $f+hf,f-hf$ would give a nonzero obstruction on at most four positions.

**OPEN.** The test does not exclude supports of five, six or seven positions. There is no assertion that an obstruction exists. Reproduce with `python3 -B check_fano.py` using Python 3.9 or later and a C++17 compiler, with assertions enabled. The [Python driver](check_fano.py) constructs the coordinate system using [the group implementation](check_digits.py). The [finite search](fano.cpp) and [recorded output](check_fano.out) use exact integer operations.
