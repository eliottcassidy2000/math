# The remote Jordan blocks detect eleven-fold boundary cycles

**Conditional on an ordinary diameter-two Moore graph of degree 57.** No automorphism, regular voltage action or completion of a partial orthogonal array is assumed. The result is a necessary condition at **every** pentagon. The final sharpening uses a finite certificate. The proof does not exclude the graph.

## A local test

Choose a pentagon and list its five vertices in pentagram order, so consecutive sites are at distance two in the original pentagon. Each has 55 neighbors off the pentagon. The 275 boundary vertices form five groups of 55, joined by perfect matchings precisely between consecutive groups. Write $B$ for this boundary adjacency. Following the five matchings once gives a permutation $\sigma$ on 55 letters. A cycle of length $\ell$ in $\sigma$ contributes a boundary cycle of length $5\ell$. Call it long if $11\mid\ell$, short otherwise. Let $u$ be the number of long cycles of $\sigma$, necessarily at most five.

The other 2,970 vertices form the remote graph with adjacency $R$. Reduce $R$ modulo 11. For **each** eigenvalue $7$ and $3$, the following table gives the numbers of Jordan blocks of order at least three, subject only to the explicit exception below.

| Boundary cycles | Size 10 | Size 11 | Size 12 | All other sizes $\ge 3$ |
|---|---:|---:|---:|---:|
| Some short cycle | 0 | 0 | $2u$ | 0 |
| All long | 2 | 0 | $2u-2$ | 0 |

**Exception.** Only if the cycle type is $11^5$ or four 11-cycles with the remaining 11 letters on short cycles can the table change. For at most one eigenvalue, the triple of block counts may change by $(1,0,-1)$ or $(0,2,-2)$. The other eigenvalue still obeys the table. With a free order-11 action on the boundary fixing the pentagon, only $(0,2,-2)$ can occur. These are necessary alternatives. Integer color tables realize the exceptional marginal data, but no graph is constructed.

Thus one long cycle of length 11 with the remaining sheets short forces two size-12 blocks for each of the two eigenvalues. One cycle of length 55 instead forces two size-10 blocks. There is no contradiction with the [global walk algebra](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md) being semisimple at 11. A principal submatrix need not inherit semisimplicity.

If an order-11 symmetry fixes the pentagon pointwise and acts freely on its boundary, $\sigma$ commutes with five 11-cycles. The [five orbit slots](../moore_sporadic_11_torus_balanced_borel_and_pentagon_20261208.md) then induce a permutation of five slots with a shift modulo 11 on each link. Around a slot cycle of length $a$, zero total shift gives eleven short cycles of length $a$ and nonzero shift gives one long cycle of length $11a$. Consequently the two primary parts of the remote matrix together detect the number of slot cycles with nonzero total shift and whether every cycle has that property. It does not determine the individual nonzero shifts.

## The two incidence operators

Use the [pentagon residual equations](../moore_pentagon_residual_spectrum_20261128/README.md). For clarity, every outside boundary vertex can touch just one pentagon vertex, by girth at least five. Its unique length-two path to each nonadjacent pentagon site supplies the two boundary matchings. Each remote vertex has exactly one neighbor in each boundary group, by its five unique two-step paths to the pentagon. Write $X$ for this $2970\times275$ contact matrix. For distinct groups each ordered pair of labels occurs once among the rows, except the matching reached by traversing one or two boundary edges. In the exceptional pairs, adjacency or a two-edge route is already accounted for. Every column has 54 ones. Let $D$ have diagonal blocks $J_{55}$ and zeros elsewhere, and put $H(x)=56-x-x^2$. Then
$$
 RX=J-X(I+B),\qquad XX^\top=H(R)+J,\qquad X^\top X=H(B)+J-D.
$$
The first two are blocks of $A^2+A=56I+J$ for the full adjacency $A$. The last follows from the ordered pairs just counted.

Work over $\mathbb F_{11}$. Take $\lambda\in\{3,7\}$ and $\mu=-1-\lambda$. Restrict to the generalized eigenspaces $E$ of $B$ at $\lambda$ and $V$ of $R$ at $\mu$. They have nondegenerate dot products since the matrices are symmetric and distinct primary factors give orthogonal summands by Bézout. The respective row sums $2$ and $52$ differ modulo 11 from the two roots, so the displayed $J$ terms vanish on these spaces. The rectangular operators $F=X:E\to V$ and $G=X^\top:V\to E$ are well-defined by the first equation and its transpose. Put $T=H(B)|_E$. Then
$$
 FG=H(R)|_V,\qquad GF=T-D,\qquad TD=DT=D^2=0,\qquad FD=0.
$$
Indeed $D$ commutes with $B$ and its image on $E$ consists of class-constant waves, meaning vectors constant on each of the five groups whose five constants form a $\lambda$-eigenvector of the 5-cycle. These sum to zero, and $X$ annihilates them. The square of $D$ is $55D$. The roots $3,7$ of $H$ are simple, so $T$ and $FG$ have the Jordan block sizes of $B-\lambda I$ and $R-\mu I$ on their respective spaces.

## What a rational spectrum cannot see

On a boundary cycle let $S$ shift cyclically, so $B=S+S^{-1}$. The two roots of $z+z^{-1}=\lambda$ are a reciprocal pair of primitive fifth roots in $\mathbb F_{11}$, namely $3,4$ for $\lambda=7$ and $5,9$ for $\lambda=3$. The cyclic module for $S$ is the quotient by $z^{5\ell}-1$. Each of these roots occurs with multiplicity 11 on a long cycle and 1 on a short cycle, since $\ell\le55$. The map $z\mapsto z+z^{-1}$ has nonzero derivative there. Hence $T$ has two size-11 blocks on each long cycle and two size-one blocks on each short one. In particular
$$
 L=\operatorname{im}T^{10}=\operatorname{im}T\cap\ker T
$$
has dimension $2u$. Its vectors vanish on short cycles. On each long cycle they are period-five waves $w_i$, one coefficient per group, satisfying $w_{i+1}=\lambda w_i-w_{i-1}$.

Let $U=\ker F$. We have $TU=0$. Indeed $Tx=Dx$ for $x\in U$, so $T^2x=0$. If there is a short cycle, then any nonzero class-constant wave is nonzero somewhere on that cycle, whereas $Tx$ is zero there. Thus $Dx=0$. If every cycle is long, $\ker T^2\subseteq\operatorname{im}T$, so $DT=0$ again gives $Dx=0$.

This already gives a precise loss formula. Write
$$
 h=\dim(U\cap L),\qquad z=\dim(U\cap T^{10}\operatorname{im}G).
$$
Since $G$ is adjoint to $F$, its image is $U^\perp$, which contains $\operatorname{im}T$. For $j\ge2$ we have $(FG)^j=FT^{j-1}G$, by the identities with $D$. For $2\le j\le10$ its rank is
$$
 2u(12-j)-2h.
$$
Indeed $\operatorname{rank}T^{j-1}G=\operatorname{rank}FT^{j-1}=\operatorname{rank}T^{j-1}-h$ by transposition. The image of $T^{j-1}G$ contains $\operatorname{im}T^j\supseteq L$ and its intersection with $U$ is exactly $U\cap L$. This costs $h$ more. At $j=11$ the second loss is $z$ rather than $h$, so the rank is $2u-h-z$. At $j=12$ it is zero. Taking second differences of ranks, the only possible sizes above two are
$$
 \#10=h-z,\qquad \#11=2z,\qquad \#12=2u-h-z.                \tag{1}
$$
Everything so far is independent of computation. In particular $u$ can already be recovered by subtracting the rank of the third power of $H(R)|_V$ from the rank of the second and dividing by two.

## Which waves can actually vanish on all remote rows?

A vector in $U\cap L$ assigns one of the 121 possible five-site waves to each cycle of $\sigma$, zero on every short cycle. Call the distinct waves colors. A cycle with length $\ell$ contributes $\ell$ copies of its color in each boundary group. Each total color count is a multiple of 11, even the zero color since the counts sum to 55. Consequently there are at most five colors, with multiplicities $11m_a$ for positive integers $m_a$ adding to five.

Compress each of the 2,970 rows of $X$ to its five colors $a_0,\ldots,a_4$. The condition $Fx=0$ is exactly
$$
 \sum_{i=0}^4 w^{(a_i)}_i=0 \pmod {11}.                       \tag{2}
$$
The missing matching for every pair of columns preserves color, because it travels along a boundary cycle. Add $11m_a$ copies of the constant row of color $a$ for every $a$. These satisfy (2) since each wave sums to zero. This step completes only the **color counts**, with no assumption that any additional row of actual labels exists. The resulting $55^2$ rows have pair counts $121m_am_b$ in every two columns and one-column counts $605m_a$.

Here is a small contrast that explains why these counts matter. For just two colors subtract one wave from all colors. The other wave is nonzero with at least four nonzero entries, since a nonzero order-two recurrence has at most one zero among these five sites (the reciprocal roots have quotient of order five). No proper nonempty subset of its nonzero entries can sum to zero unless it contains an opposite pair. A five-entry wave with no zero cannot contain an opposite pair. Indeed for $w_i=a\zeta^i+b\zeta^{-i}$, $w_i=-w_j$ implies $b=-a\zeta^{i+j}$ and hence a zero at the midpoint modulo five. For a four-entry support the nonzero entries are two opposite pairs, with distinct values up to sign since $\lambda\ne\pm1$. Thus (2) requires equality of color at some fixed pair of positions in both cases, contradicting the positive mixed counts. The certificate below deals uniformly with two through five colors.


**Finite separation.** A row $a$ has the feature vector $b(a)$ consisting of 1, the indicators of each nonzero color index at each position and all their products for distinct positions. Index 0 denotes a reference color. Divide the required totals by 121 to obtain the target vector $y$ with respective coordinates $25,5m_c,m_cm_d$. For each choice of distinct waves the program seeks an integer $z_*$ with
$$
 b(a)\cdot z_*\le0\quad\text{for every row satisfying (2)},\qquad y\cdot z_*>0.           \tag{3}
$$
Such a separator rules out even a nonnegative real mixture of allowable rows. The LP routine proposes coefficients, the program rounds them, subtracts the largest row evaluation from the intercept and verifies (3) by signed integer arithmetic. With 181 coordinates at most, the initial absolute coefficients at most $2\cdot10^6$, and all entries of $y$ at most 25, the evaluation including the intercept correction is far below the signed 64-bit bound. Failure to produce an exact separator is never treated as a rejection.

It suffices to compute for $\lambda=3$, since permuting sites by doubling transforms the recurrence parameter to $\lambda^2-2=7$ and preserves the requested pair data. For each partition of 5 into at least two parts we designate a reference wave so the other weights are equal. Subtract the reference wave, which preserves (2), and choose the other distinct nonzero waves as an unordered set. Rotate or reflect the positions and multiply the waves by any common nonzero scalar. When all weights are equal one may subtract any of the waves as reference. Each discarded candidate is related by such a transformation to an actual tested one. The subset index in the program is the combinatorial number system $\sum_{j=1}^{k-1}\binom{i_j-1}j$ on increasing nonzero wave indices. It is bijective, by first separating subsets by their maximum element and then recursing.


**FINITE-EXACT result.** The six runs of [jordan.py](jordan.py) give the following counts.

| $m$ | Representatives | Integer separators |
|---|---:|---:|
| $(4,1)$ | 3 | 3 |
| $(3,2)$ | 3 | 3 |
| $(3,1,1)$ | 86 | 86 |
| $(1,2,2)$ | 86 | 86 |
| $(2,1,1,1)$ | 2,885 | 2,885 |
| $(1,1,1,1,1)$ | 16,691 | 16,680 |

Index a wave by $11w_0+w_1$, using least nonnegative residues. With $\lambda=3$, the following are the surviving sets, up to the transformations above. The second column is the variance numerator
$$
 Q=5\sum_{a=1}^5 w^{(a)}\cdot w^{(a)}
 -\left(\sum_{a=1}^5 w^{(a)}\right)\cdot\left(\sum_{a=1}^5 w^{(a)}\right)\pmod{11}.
$$
Its vanishing is independent of all normalizations.

| Wave indices | $Q$ | Actual rows in a color witness |
|---|---:|---:|
| 0,12,24,36,84 | 6 | 2,970 |
| 0,12,24,50,86 | 5 | 2,970 |
| 0,12,25,48,75 | 7 | 2,970 |
| 0,12,29,36,115 | 3 | 2,970 |
| 0,12,29,58,75 | 5 | 2,970 |
| 0,16,32,37,53 | 0 | 270 |
| 0,16,32,37,58 | 0 | 270 |
| 0,16,32,37,74 | 0 | 270 |
| 0,16,32,37,79 | 0 | 270 |
| 0,16,32,53,58 | 0 | 270 |
| 0,16,32,53,79 | 0 | 270 |

These exceptions are sharp for the stated marginal test. The integer lists in [tables.json](tables.json) give multiplicities of rows satisfying (2), in lexicographic order. The [witness checker](witnesses.py) verifies the required counts **before** adding any constant rows. The 2,970-row version has 110 occurrences of each equal color pair and 121 of each distinct pair in any two columns. The 270-row version divides these by eleven, and can itself be repeated eleven times. Because one-column counts and the total are included, dropping the indicators for reference color 0 loses no conditions. Every witness has distinct wave values at every site across the five colors.

## Why at most one extra dimension survives

A nonconstant wave assignment in $U\cap L$ must use five colors each of multiplicity 11. Every long cycle therefore has length exactly 11, and all short cycles have color zero, so their total length is either 0 or 11. The resulting partition of the letters into five classes is canonical: take each long cycle and, if needed, pool all short cycles into one class.

Write $K_\lambda$ for the two-dimensional space of class-constant waves (constant within each boundary group). If all cycles are long, $U\cap L$ contains $K_\lambda$. Otherwise its intersection with $K_\lambda$ is zero. Fix a site and two of the five letter classes just described. Subtracting the values of their waves there defines a linear functional on $U\cap L$. Any nonconstant assignment takes distinct values at that site, by the eleven-set list. The kernel of this functional is therefore exactly $K_\lambda\cap L$. Thus
$$
 h=h_0+\epsilon_\lambda,\qquad h_0=\begin{cases}2&\text{all long},\\0&\text{otherwise},\end{cases}
 \qquad \epsilon_\lambda\in\{0,1\}.
$$

In fact $\epsilon_3+\epsilon_7\le1$. If both were one, normalize the first assignment using its transformations. The second assignment then uses the same five letter classes. Its relative permutation of the classes is arbitrary, and its relative permutation of sites has the form $i\mapsto j\pm2i$ modulo 5. Wave translations and nonzero scalings do not change the row test. For each of $11^2\cdot120\cdot10=145{,}200$ alignments, [double.py](double.py) retains rows satisfying both instances of (2). Only 174 alignments have every ordered pair of colors represented at each pair of sites. All 174 admit an exact separator (3). This is a second **FINITE-EXACT** step.

## Determining the loss at the last power

On $L$ put the bilinear form
$$
 [x,y]=x\cdot b_y,\qquad T^{10}b_y=y.
$$
It is well-defined, symmetric and nondegenerate because $T$ is self-adjoint and $L=\operatorname{im}T^{10}$. The orthogonal complement of $U\cap L$ for this form equals $T^{10}\operatorname{im}G$. Indeed the latter is orthogonal by $FU=0$, and both have dimension $2u-h$ by the earlier rank count. Consequently $z$ is precisely the dimension of the radical of this form restricted to $U\cap L$.

On a long cycle $\ell=11a$, the restriction of $T^{10}$ to its primary space is
$$
 (S^{5a}-I)^{10}=\sum_{j=0}^{10}S^{5aj}.
$$
To see this, the Laurent polynomial $H(t+t^{-1})$ and $t^{5a}-1$ have simple zeros at each of the two relevant fifth roots. Their quotient at either root is a unit in $\mathbb F_{11}$ whose tenth power is 1. The tenth powers therefore agree modulo the eleventh power of each linear factor. The displayed sum follows by the binomial theorem in characteristic eleven. For a wave $y$, take its values on $5a$ consecutive sites and zero elsewhere, then project orthogonally to the primary space. The projection commutes with $S$, so this gives a lift $b_y$. Pairing with $x\in L$ ignores the projection. Thus
$$
 [x,y]=\sum_{\ell=11a} a\sum_{i=0}^4 x_{\ell,i}y_{\ell,i},
$$
with a separate summand for each long cycle.

When all cycles are long, restriction to $K_\lambda$ is five times the ordinary form on the $\lambda$-eigenspace of the 5-cycle. This is nondegenerate, by symmetry and diagonalizability of the 5-cycle in characteristic 11. If $\epsilon_\lambda=0$, this proves $z=0$ in every case. If $\epsilon_\lambda=1$, then $z$ is either 0 or 1. In the all-long case, centering the five waves by subtracting their mean gives the orthogonal complement of $K_\lambda$ in $U\cap L$, a line of norm $Q/5$. In the mixed case, translate the representative so the pooled short class has wave zero. Then $U\cap L$ is the single line with norm $\sum_a w^{(a)}\cdot w^{(a)}$ using that translation. A zero norm gives $z=1$, a nonzero norm gives $z=0$. Substitution in (1) proves both exceptional changes to the table.

## The extra test from a free 11-action

Suppose an automorphism of order 11 fixes the pentagon pointwise and acts freely on the boundary. It acts freely on the remote vertices as a fixed one would have fixed unique contacts. In the exceptional cycle types each of the four or five long cycles is preserved: an order-11 permutation of at most five long cycles is trivial. The pooled short class, if present, is preserved too. Thus every row of colors repeats in orbits of eleven. Equivalently the permutation of the five orbit slots around the pentagon must be the identity, with four or five nonzero shifts.

Work now with the 270 remote orbits. Add one constant row for each of the five colors to get 275 rows with pair counts 11. Lift wave entries arbitrarily to integers. Summing the squares of the left side of (2) over these rows gives a multiple of 121. From the pair counts it equals
$$
 11\left(5\sum_{a,i}(w_i^{(a)})^2
 -\sum_i\left(\sum_a w_i^{(a)}\right)^2
 +\left(\sum_{a,i} w_i^{(a)}\right)^2\right).
$$
Since each wave sums to zero modulo 11, division by 11 gives $Q=0$. This excludes the first five representatives. In each remaining set the waves are scalar multiples of $(1,5,3,4,9)$, the consecutive powers of 5 modulo 11. This line has zero dot product with itself. Its translates, after centering or after setting the short color to zero, therefore force $z=1$. This proves the assertion for the five slots of eleven letters. The 270-row witnesses show exactly why the pair counts alone go no further.


## Saturation and the Smith invariants

Let $c$ count short cycles and $\epsilon=\epsilon_3+\epsilon_7$. There is no case $c=1$ since short lengths must sum to a multiple of 11. Over the rationals $X$ has rank 271 and kernel $K$, the space of group-constant vectors whose five values sum to zero. Indeed $X$ kills precisely these among group-constant vectors. On the space of vectors summing to zero within each group, $X^\top X=H(B)$ is positive definite since the eigenvalues of the real symmetric $B$ belong to $[-2,2]$. These two summands are orthogonal for the Gram matrix.

Modulo 11 the full kernel of $X$ is the sum of the two spaces $U$ above. On the other primary summands, $X^\top X$ is invertible since $H(B)$ is invertible and $J-D$ commutes with it and has square zero. The two remaining summands have images in distinct primary spaces for $R$. If $c=0$, then $U=U\cap L$. If $c>0$, restriction of $U$ to the short cycles has kernel $U\cap L$, and $DU=0$ forces the sum of the short waves weighted by their lengths to vanish. This leaves at most $2(c-1)$ dimensions of short data, including the two dimensions of $K_\lambda$. Hence
$$
  \operatorname{rank}_{11}X=
  271-\epsilon\quad(c=0\text{ or }2),\qquad
  \operatorname{rank}_{11}X\ge275-4(c-1)-\epsilon\quad(c\ge3).
$$
Here $\operatorname{rank}_{11}$ is rank over $\mathbb F_{11}$. In particular for $c=0$ or 2 there is at most one nonunit nonzero Smith entry at 11. For those same $c$, the number of size-two Jordan blocks at either tested root is **zero**. To see this, $U$ is the sum of $K_\lambda$ and $U\cap L$, totally isotropic for the ordinary dot product. Indeed $K_\lambda$ repeats its entries 55 times, and $L$ is orthogonal to $\ker T$. Thus
$$
 \operatorname{rank}FG=\dim E-2\dim U=22u+2c-4-2\epsilon_\lambda.
$$
By (1) the blocks of size at least three already account for the full rank, namely $22u-2h$. This last equality uses $c=0$ or 2.

**Exponent bound without a restriction on $c$.** Every nonzero Smith entry of $X$ has 11-adic valuation at most two, and at most one if $u=0$. Work over $\mathbb Z_{11}$, the 11-adic integers. On each boundary cycle of length $5\ell$, factor
$$
 H(t+t^{-1})=-t^{-2}(t^2-7t+1)(t^2+8t+1).
$$
The four distinct residue roots lift uniquely by correcting one digit at a time using the invertible derivative. For each lifted root $r$,
$$
 (r^5-1)/(r-1)=r^2((r+r^{-1})^2+(r+r^{-1})-1)=55r^2 .
$$
It follows that $v_{11}(r^{5\ell}-1)=1+v_{11}(\ell)$, by the binomial expansion first for powers prime to 11 and then for the eleventh power. The inverse of $S-rI$ has denominator dividing $1-r^{5\ell}$, by multiplying by the corresponding finite geometric sum. Partial fractions for $1/H(t+t^{-1})$ have integral coefficients at the simple poles since all root differences are units. Thus $11^b H(B)^{-1}$ is integral for $b=1+\mathbf1_{u>0}$.

If $Xy$ is divisible by $11^{b+1}$ then $H(B)y$ differs from a vector divisible by $11^{b+1}$ by a group-constant vector. The rational inverse of $H(B)$ preserves that subspace. Applying it shows that $y$ is group-constant modulo 11, and $Xy\equiv0$ puts its reduction in $K$. In a Smith basis, any nonzero entry divisible by $11^{b+1}$ would give a vector with reduction independent of the reductions of the exact kernel. This proves the bound.

**The remote Smith form at saturation.** When $\operatorname{rank}_{11}X=271$, for example when $c=0$ or 2 and $\epsilon=0$, the nonzero Smith entries of $H(R)$ over $\mathbb Z_{11}$ consist of **267 units and four associates of 11**, with 2,699 zero entries. Indeed, putting $P=\mathbb Z_{11}^{275}$,
$$
 H(R)=X M X^\top,\qquad M=I-J_{275}/25.
$$
This uses $X\mathbf1=5\mathbf1$. The matrix $M$ is a unit since it reduces to the identity plus a square-zero operator. It preserves $K^\perp$. The rank equality says the image of $X$ is saturated, meaning it equals the intersection of its rational span with the ambient lattice. The transpose then has saturated image $K^\perp$ as well, by the same Smith entries. The torsion in the cokernel of $H(R)$ is therefore
$$
 X(P)/X(K^\perp)\simeq P/(K+K^\perp).
$$
Here $K$ denotes the exact kernel lattice. It is primitive, so every functional on $K$ extends to $P$. Pairing with $K$ identifies the last quotient with the cokernel of the Gram form on $K$. In the basis of the first four group indicators minus the last, the Gram matrix is $55(I_4+J_4)$ with $\det(I_4+J_4)=5$. This proves the stated Smith form.

More generally, if the nonzero Smith entries of $X$ have total 11-adic valuation $e$, then those of $H(R)$ have total valuation $4+2e$. The index of $X(P)$ in its saturation contributes $e$. The index of $X(K^\perp)$ in $X(P)$ contributes four as above. Finally $M X^\top$ has image of index $11^e$ in $K^\perp$ and $X$ is injective there, giving the other $e$. In particular when $c=0$ or 2 the only possible totals are $4,6,8$.

## Reproduction and remaining boundary

Run from this directory with Python 3.10, NumPy 2.2.6 and SciPy 1.15.3.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B jordan.py
python3 -B witnesses.py
python3 -B double.py
```

The first and third runs check integer separators. The second reads the supplied integer witnesses. The option `--rebuild` on the second run asks an integer optimizer for fresh witnesses and overwrites `tables.json`. The proof requires only the exact checks. No run enumerates candidate graphs.

**OPEN.** The remaining question at the five-color boundary is whether a surviving table lifts to distinct labels, the missing matching in each pair of groups, and all the remote adjacency equations simultaneously. The orbit version also needs the differences of the eleven labels in a pair of slots, information erased by the color map. A lift must explain the extra remote Jordan blocks and the loss of lattice saturation together. Conversely, even eliminating all eleven color exceptions would constrain the local matrices and would still leave graph existence open.

