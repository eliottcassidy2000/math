# Square-sum births, the 25-site Leech chart, and divisor balance at 4

**Proved:** an all-orders last-birth formula for perfect-power sum graphs; exact lattice and Golay comparisons for the proposed sizes; and a classification for the divisor convention that makes 4 balanced. The classical Leech construction is not claimed as new. No implication for Chan–Pak or the existence of odd perfect numbers is assumed.

## 1. The actual shift is from vertex counts to edge counts

Let \(Q_n\) have vertices \(1,\dots,n\) and an edge when the distinct endpoints sum to a square. After 12, freeze the earlier edges and retain a new vertex only when it has exactly one earlier neighbor **in the full prefix**, not in the graph left by pruning.

| Initial component | Edges at 12 | Retained additions | Final edges |
|---|---:|---|---:|
| \(2,7,9\) | 2 | \(9-16\) and \(7-18\) | 4 |
| \(12,4,5,11\) | 3 | none | 3 |
| \(10,6,3,1,8\) | 4 | \(8-17\) | 5 |

Thus the counts become \(4,3,5\) in lineage order, not \(3,4,5\) in that order. The first resulting tree branches at 7. This recovers the [pruned tripartition](../session147_square_sum_20261103/tripartitions/RESULTS.md) and explains why the [forest transfer](../session32_square_monster_20261023/CAT_MAP_PATH_FORESTS.md) distinguishes its 52 rooted forests from the 55 of a five-vertex path. The labels of the three last one-edge births are **16,17,18**. At 19, the contacts are both \(19-6\) and \(19-17\); if 19 is restored after pruning, it closes the six-cycle \(6,3,1,8,17,19,6\). In the **full** prefix the alternative \(6,10,15,1,8,17,19,6\) has seven edges. Together they give the [theta](../nine_wedge_cube_e61_20261129/SQUARE-SUM.md) at 19. Pruning genuinely changes the object; the process of pruning by birth degree must not be conflated with forming a prefix or recomputing the retained degrees dynamically.

More generally, for the graph whose permitted sums are perfect \(m\)-th powers (\(m\ge2\)), write \(d_m(n)\) for the number of earlier neighbors. Then
\[
d_m(n)=\lfloor(2n-1)^{1/m}\rfloor-\lfloor n^{1/m}\rfloor.
\]
For every \(k\ge0\), the **last** vertex with at most \(k\) earlier neighbors is
\[
A=\left\lfloor\frac{k+1}{2^{1/m}-1}\right\rfloor,\qquad
L_m(k)=\min\big((A+1)^m-1,\ \lfloor(A+k+1)^m/2\rfloor\big).
\]
Proof: fix \(a=\lfloor n^{1/m}\rfloor\). The allowed \(n\) lie between \(a^m\) and the smaller of \((a+1)^m-1\) and \(\lfloor(a+k+1)^m/2\rfloor\). The interval is nonempty exactly when \(a\le A\) (for positive \(a\)); its upper endpoint is increasing in \(a\). At \(L_m(k)\) the degree is exactly \(k\), since the next step can increase the number by at most one: two consecutive newly exposed sum labels cannot both be perfect \(m\)-th powers. For squares the first last-birth labels are \(4,18,50,84,144\). The anchor \(A\) is the Beatty sequence \(\lfloor(1+\sqrt2)(k+1)\rfloor\). This strengthens the [birth-count inversion](../sum_product_birth_tomography_20261130/README.md) for an explicit family. For comparison, when sums are even perfect numbers the birth-degree cap is instead one *at every order*, with the nonzero windows isolated by the ratio of consecutive targets.

## 2. Two readings of 24 with different gluing

### The full 25-site reading

The displayed sizes \(12,4,3,4,1,1\) add to **25**. Put these on consecutive blocks of \(1,\ldots,25\): the last singletons are 24 and 25. In the connected graph \(Q_{25}\) every edge gives a vector \(e_i-e_j\). These generate exactly the rank-24 lattice \(A_{24}\): along a graph path they sum to the difference between its endpoints, and arbitrary coordinate differences generate the integral zero-sum lattice. This step uses connectivity, not a claimed square-specific property of its abstract edge lattice.

The proposed blocks split the real zero-sum space into **19 within-block directions and five block-mean directions**. Set \(b=(12,4,3,4,1,1)\). The integral within-block lattice has determinant \(\prod b_i=576=24^2\). The integral block-constant lattice has determinant \(25\prod b_i=14400=120^2\): use \(c_1,\ldots,c_5\) as independent integer block values and the last singleton value \(c_6=-\sum_{i=1}^5 b_ic_i\); its Gram matrix is \(\operatorname{diag}(b_1,\ldots,b_5)+bb^{\mathsf T}\), using the truncated vector on the right. The orthogonal sum has index \(576\) in \(A_{24}\). Its full glue quotient is \(\bigoplus_i\mathbb Z/b_i\), by recording the block sums modulo \(b_i\) and using a singleton to adjust the total to zero. Thus the split is rational but not an integral direct sum. In particular the two 4-site blocks need not encode identical births: their profiles are \((2,2,2,1)\) and \((2,2,2,2)\).

Here is an explicit **classical Leech neighbor on these same sites**. It complements the repo's [two 13-site blocks](../monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md), where two constant directions are removed rather than one. Put \(R=A_{24}\), \(\rho=(i-13)_{i=1}^{25}\), and
\[
\lambda_5=e_1+\dots+e_5-\tfrac15\mathbf1,\quad
L=R+\mathbb Z\lambda_5,\quad
L_0=\{x\in L:(x,\rho)\equiv0\bmod25\}.
\]
The vector \(\lambda_5\) has norm squared 4, is integral against \(R\), and has order 5 modulo \(R\). Hence \(L\) is even unimodular since \(\det R=25\). The roots of \(L\) are exactly the coordinate differences: the minimum squared lengths in nonzero fractional cosets are 4 and 6 according as the common fraction is \(\pm1/5\) or \(\pm2/5\). To see the minima, shifting a unit from a maximal to a minimal coordinate decreases squared length if their difference exceeds one. The minimizing entries therefore consist of the two adjacent representatives of the common fraction around zero (or a single common value if zero), with multiplicities fixed by total sum zero.

Choose \(\alpha=e_i-e_{i+1}\), and set \(v=\rho/25+\alpha\). We have \(\rho^2=1300\), \((\rho,\alpha)=-1\), \(v^2=4\), and \(25v\in L_0\). Thus \(L_0+\mathbb Zv\) is even integral. Since \([L:L_0]=25\) (witness \(\alpha\)) and \(v\) has order 25 modulo \(L_0\) (test consecutive coordinate differences), it is unimodular.

For rootlessness, the zero coset of \(L_0\) has no coordinate differences, since their \(\rho\)-pairing is a nonzero integer of magnitude at most 24. In the coset \(kv+L_0\) with \(5\nmid k\), coordinate fractions are a permutation of all 25 residue fractions with denominator 25. Centering them gives a lower bound \(1300/625>2\) for squared length. If \(k=5h,\ 1\le h\le4\), centering gives lower bound exactly 2, and equality forces each coordinate \(y_i=\langle h\rho_i+j\rangle_5/5\), where \(\langle\cdot\rangle_5\) takes representatives \(-2,-1,0,1,2\) and \(j\) is one common offset. For these 20 putative roots, write \(x=y-kv\). It could belong to \(L_0\) only if
\[
(y,\rho)=\sum_{t=-2}^{2}t\langle ht+j\rangle_5\equiv 5h\pmod{25}.
\]
Indeed the sum of the five \(\rho_i\) in each class \(t\) is \(5t\), and \((kv,\rho)=51k\). The sets of possible values, for \(h=1,2,3,4\), are \(\{-5,0,10\},\{-5,0,5\},\{-5,0,5\},\{-10,0,5\}\); none passes its congruence. This proves rootlessness, so this is the Leech lattice by the classical uniqueness theorem. See [Borcherds on the Conway–Sloane constructions](https://math.berkeley.edu/~reb/papers/leech/leech.pdf) and [Shimada's Niemeier–Leech construction](https://www.math.sci.hiroshima-u.ac.jp/shimada/preprints/LeechNiemeier/LeechNiemeier.pdf).

Which graph edges can themselves supply \(\alpha\) as this **norm-four** shift? For \(i<j\), replacing \(\alpha\) by \(e_i-e_j\) has squared length \(2+(52-2(j-i))/25\), equal to four iff \(j-i=1\). In \(Q_{25}\) the only such contacts are \(4-5,12-13,24-25\), because \(2i+1=3^2,5^2,7^2\) respectively. In particular the last two singleton blocks really are joined by a distinguished edge. All three choices give the *same* lattice: the difference of two consecutive coordinate differences is in \(L_0\). The graph supplies these contacts after one chooses the numerical order for \(\rho\); the lattice does not reconstruct the square-sum graph from its unlabeled incidence data.

### The doubled 12-contact reading

There is also \(24=12+12\), with the first 12 **sites** and the 12 filtered **edge contacts**. They both split into \(3,4,5\). Do not confuse the two incidence lattices: the first graph spans \(A_2\oplus A_3\oplus A_4\), of rank nine and determinant 60; the latter spans \(A_3\oplus A_4\oplus A_5\), of rank 12 and determinant 120. In particular the latter's determinant is the square root of the block-mean determinant above, not a rank-five isometry. Doubling the latter lattice does not even admit a unimodular overlattice: at 3 the two copies have identical cyclic order-three discriminant forms coming from \(A_5\), whose orthogonal sum is anisotropic modulo 3 (\(-1\) is a nonsquare). Hence no isotropic subgroup of the required order three locally.

The *code* provides a different, exact glue. Use a dodecad \(D\) and its complement \(D^c\) in the [binary Golay code](../session97_overnight_arithmetic_carriers_20261029/leech/GOLAY_LEECH_SUM_GUARD.md). A word supported on \(D\) is either 0 or \(D\), since an octad contained there would differ from \(D\) by a forbidden weight-four word. By symmetry the kernel of restriction to \(D\) has dimension one, so its image is the entire 11-dimensional even-weight space of \(D\) (evenness by self-orthogonality against \(D\)). It follows that restriction to the two dodecads defines a bijection between their even subsets modulo complement, preserving the quadratic form \(|S|/2\bmod2\). The size-four block on the first half can therefore be extended in exactly one way by a size-four block on the second half: the matching coset is nonzero and its weights must be \(4,8\). In fact this gives a bijection of all 495 tetrads between the two halves.

Place the initial 12 vertices on the first half, then choose the labels of the 12 filtered edges on the second so that its four-edge block is this matched tetrad. Each half's block-constant even words are spanned by the full half and its four-block, because the other two block sizes are odd. After matching, the code on the six blocks is three-dimensional, generated by \(D,D^c\) and the two tetrads' union. Its weight enumerator is \(1+z^8+4z^{12}+z^{16}+z^{24}\); with unmatched tetrads the dimension drops to two. This is a measurable condition, not just a \(3+4+5\) coincidence. It needs a chosen labeling, and the four-vertex block and four-edge block come from **different** original components. See [Allcock's primary treatment of Golay coordinates in the Leech lattice](https://web.ma.utexas.edu/users/allcock/research/algor.pdf).

## 3. Counting perfection: 4 joins, and only 28 is perfect in both senses

The [old convention](../trijection_reset_20261020/arithmetic.md) counted only \(1<d<N\), giving \(F=U+S\) just for \(p,p^3,p^2qr\) with distinct prime letters. Then 4 has \((F,U,S)=(1,1,1)\), hence is not balanced. Count instead \(1<d\le N\) for **all three** quantities. Now 4 has \((2,1,1)\). The prime and squarefree counters both see 2; only \(F\) sees 4. Adding 1 to all divisor universes would not alter the defect, since it adds equally to \(F\) and \(S\).

**Classification under this changed convention:** the balanced integers \(N\ge2\) are exactly \(p^2,p^2q\). Indeed for \(r=\omega(N)\), the new equation is \(\tau(N)=2^r+r\), with prime powers \(a_i\ge1\). Squarefree \(N\) cannot solve it. For \(r=1\) the equation gives \(a_1=2\); for \(r=2\) the product is six, giving exponents 2 and 1; for \(r=3\) the product would be eleven, impossible. For \(r\ge4\) even the smallest nonsquarefree product \(3\cdot2^{r-1}\) exceeds \(2^r+r\). Thus **4 is the first balance point**, not an aliquot perfect number. However, the changed convention has exactly one classical perfect number in common with its balanced family: **28**. Prime squares are deficient. For odd \(p^2q\) the abundancy ratio is bounded by \((1+1/3+1/9)(1+1/3)=52/27<2\); for \(q=2\) and \(p\) odd the perfect equation would give \(p^2-3p-3=0\); for \(p=2\) it says \(7(q+1)=8q\), hence \(q=7\). This contrasts with the [old balance's empty perfect intersection](../session84_guarded_unification_20261028/BALANCE_AND_EXCESS.md), without supposing that all classical perfect numbers are even.

### A literal injection from factors into square-sum geometry

Allow the single boundary site 0. For every \(N\ge2\) the **common neighbors of 0 and \(4N\)** are exactly the sites
\[
y=(v-u)^2,\qquad uv=N,\quad 1\le u<v,
\]
because their two square-root labels are \(v-u,v+u\). Conversely any two such square labels differ in squares by \(4N\), so their sum and difference are both even and halve to positive integer factors. Distinct pairs give distinct sites because \(v-u=N/u-u\) is strictly decreasing in the smaller factor. No displayed \(y\) equals \(4N\) (this would force the rational ratio \(v/u=3+2\sqrt2\)). The outer pair \((1,N)\) is exactly the largest neighbor, \((N-1)^2\). An actual wedge has two markings, identifying the recovered divisors \(u\) and \(v\). The diagonal pair for a square \(N\) degenerates to \(y=0\), so it needs a *separate*, one-mark record if the graph is simple. The proper-divisor convention removes both outer marks. The convention making 4 balanced removes only the unit mark, retaining \(N\). After this boundary adjustment, the balance is literally equality between the numbers of marked nonsquarefree and marked prime divisors on the square-sum chart. This extends the [difference-of-squares endpoint test](../session147_square_sum_20261103/tripartitions/RESULTS.md) beyond a numerical analogy. It also explains why the boundary zero matters: it is the same additional site that realizes the \((3,4,5)\) square-root triangle \((0,9,16)\), but must not be mistaken for an ordinary loop or doubled square-root divisor.

## Replay

Run node verify.js. It checks the full and filtered edge sets, first power-graph thresholds for three exponents, the 20 centered-coset tests, the 495 Golay tetrad matches, and the divisor/wedge formulas through \(N=400\). The all-size claims use the proofs above, not extrapolation from this range.
