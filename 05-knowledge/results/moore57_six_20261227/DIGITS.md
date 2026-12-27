# Three residues, a projective line and four branches

**PROVED conditional on a degree-57 Moore graph, with FINITE-EXACT calculations.** There is a 56-point permutation action of $P\Gamma L_2(8)$ directly obtained from the three block sizes $7,8,9$. If the six matchings of four selected branches can be written in that action, **every** prescription on their 224 leaves extends to a global $-8$ eigenfunction modulo 71 in exactly $71^{1296}$ ways. The same holds for the $7$ eigenvalue, in $71^{1505}$ ways, with just one local chart left open. In particular **both** statements hold for every such chart whose closed transport group has order greater than 56.

The [earlier result](../moore57_four_20261227/REGULAR.md) covers every regular group of order 56 for $-8$. Here the order can reach 1,512 and the action need not be regular. The hypothesis only concerns six internal matchings. There is no assumed action on the rest of the graph. The result neither forces a given four-branch set to have these labels nor constructs a graph.

## From the two supplied pages to a 56-point action

Use the definitions on pp. 1–2 of Pingyou Ltd, *The Prime Encoding of Decimal Arithmetic in Three Dimensions*, supplied as two images. For $n=Aq^2+Bq+C$ the three residues modulo $q-1,q,q+1$ are represented by $A+B+C,C,A-B+C$. For even $q$ these moduli are pairwise coprime. Their product $q^3-q$ is exactly the size of the interval $[q,q^3)$ of integers. At $q=8=1000_2$ the three sizes are $7,8,9=1001_2$ with product 504. The three ones specify $505=5\cdot101$. Its compositeness illustrates the limitation of testing primes dividing the product.

There is a group structure on the same set that makes the eight octants and the extra mark operational. Put
$$
 K=\mathbb F_2[t]/(t^3+t+1),\qquad
 G=SL_2(K)=PGL_2(K)
$$
using the unique determinant-one representative of each projective matrix. Indeed squaring is bijective on $K^\times$. Choosing a nonzero first column and then a column with determinant one gives $|G|=63\cdot8=504$.

The projective line consists of the eight vectors of $\mathbb F_2^3$ together with $\infty$. Multiplication by $t$ fixes $0$ and $\infty$ separately and cycles the other seven labels. The triples
$$
 t^a\{1,t,t^3\},\qquad a\in\mathbb Z/7,
$$
are exactly the seven Fano lines since $1+t=t^3$ and the six directed nonzero differences of $\{0,1,3\}$ occur once each. A common shift changes the line. Negation of all exponents gives the converse cyclic presentation.

Write $B$ for the stabilizer of $\infty$, the affine maps $x\mapsto ux+v$ on $K$, of order 56. Take $T$ to be the multiplications of norm one on $K[w]/(w^2+w+1)$, in the basis $1,w$,
$$
 T=\left\{\begin{pmatrix}a&b\\b&a+b\end{pmatrix}:a^2+ab+b^2=1\right\}.
$$
The extension is a field since $3\nmid7$. Its multiplicative group is cyclic of order 63 and the norm is the ninth power. Thus $T$ is cyclic of order nine. A fixed projective point would make the multiplier a scalar in $K^\times$, forcing the identity. Consequently $T$ acts regularly on the nine points and $G=TB$ uniquely.

Choose a generator $\tau$ of $T$. Using the binary bits of $v$ as field coefficients, the CRT labels give the bijection
$$
 (i,v,j)\ \longmapsto\ \tau^j(x\mapsto t^ix+v).
$$
This transports a group law to the digit set. CRT addition still gives a different, abelian law. The nine coordinate has an intrinsic reflection. The matrix exchanging the two basis vectors gives $x\mapsto1/x$, interchanges $0,\infty$, fixes $1$, and conjugates $\tau$ to $\tau^{-1}$. Thus with projective origin $1$, the points $\tau^j(1)$ have the symmetry $j\leftrightarrow-j$, including $1\leftrightarrow8$ in the indices. Identifying $0$ with $\infty$ would destroy the full action since affine translations move $0$ while keeping $\infty$ fixed. For an affine arithmetic relabeling $H=2N+5$, always specify the coordinate. If $H\equiv1,8\bmod9$ then $N\equiv7,6$, respectively. If $N\equiv1,8$ then $H\equiv7,3$. The reflection itself makes no assertion about Collatz trajectories.

For the graph use $\Omega=T\backslash G$, the 56 cosets $Tg$. The subgroup $B$ acts regularly by right multiplication. Squaring the entries of a matrix gives an automorphism $\sigma$ of order three preserving $T$. The semilinear group
$$
 L=G\rtimes\langle\sigma\rangle,\qquad (h,i)(k,j)=(h\sigma^i(k),i+j)
$$
therefore has a right permutation action
$$
 (Tg)\cdot(h,i)=T\sigma^{-i}(gh).
$$
The checker verifies distinct permutations for all 1,512 elements. The size 56 is $q(q-1)$, the number of leaves per branch for degree $q(q-1)+1$. For $q=2,3,8$ these degrees are $3,7,57$ and the spectral gaps $2q-1$ are $3,5,15$. At $q=3$ the full projective group still has size $q^3-q$ but the three CRT factors are no longer pairwise coprime. The even-base construction specializes at $q=2$ to the three-point projective line with two cosets.

## The Fibonacci action changes its modulus

Page 2 defines a multiplicative map $\mathcal E$ on positive rationals by
$$
 \mathcal E(p/(p-1))=(p+1-r_p)/(p-1),
 \qquad r_p=\#\{x\pmod p:x^2-x-1=0\}.
$$
At $2,3,5$ the counts are $0,0,1$. Thus $\mathcal E(2)=3$, $\mathcal E(3)=6$, $\mathcal E(5/4)=5/4$. This proves the page's identity
$$
 \mathcal E^3(5/2)=(5/4)\cdot18=45/2
 =\varphi(1001)/\varphi^{\circ4}(1001)
$$
by the chain $1001=7\cdot11\cdot13\to720\to192\to64\to32$. Here 1001 is decimal. We use no uniqueness or prime-density assertion from the images.

The [changing Fibonacci coordinate](../catalan_moore_fibonacci_20261227/ORBIT.md) goes through $2,3,8,63$. Its next adjacent sum $71=8\cdot9-1$ has an independent characterization. The **only prime** at which
$$
 2^7=3^7=5^{-1}
$$
is 71, since $\gcd(3^7-2^7,5\cdot2^7-1)=\gcd(2059,639)=71$. Here $2^7=5^3+3$, and the common value is $57\bmod71$. The two roots of the golden polynomial mod 71 are the signed consecutive powers $-8,9$. For
$$
 F=\begin{pmatrix}0&1\\1&1\end{pmatrix},
$$
their orders are 70 and 35, so $F$ has order 70 over $\mathbb F_{71}$. The index of $8I+F$ is 71 and $F$ acts on the cyclic cokernel by $-8$. Its cube acts by $56$, matching the [level-eleven operator](../moore57_eleven_20261227/TORUS.md#the-resulting-quotient-is-exactly-the-next-fibonacci-factor).

For the multiplicative map, one residue is insufficient. Although $2^7=3^7$ in the field, their images are $3^7=57$ and $6^7=54$. **Two consecutive readings recover exactly the two exponent residues.** For $z=2^u3^v$, record $(z,\mathcal E z)$ in the subgroup generated by 2. This subgroup has order 35 and $3=2^{16}$. The exponents of those readings relative to 2 are
$$
 \begin{pmatrix}1&16\\16&17\end{pmatrix}
 \binom uv\pmod{35}.
$$
The determinant is $6\bmod35$, a unit. The update $(a,b)\mapsto(b,ab)$ is conjugate to $F$ on the exponent pair modulo **35**. The first scalar powers modulo 5 and 7 are $F^5=3I$ and $F^8=-I$ by the Fibonacci entries. Hence the first positive simultaneous scalar time is 40 and $F^{40}=6I\bmod35$, with order of $F$ equal to 80.

This proves $\mathcal E^{40}z=z^6\bmod71$ on these rationals. It fixes the fifth-root factor and inverts the seventh-root factor. With $r=2/3=48\bmod71$ of order seven, the two Fano readings $1+r+r^3=23$ and $1+r^{-1}+r^{-3}=-3$ exchange under this change of generator. Their product is 2 by the difference property. The map acts on the individual multiplicative terms here. There is no assumption of additivity. The fixed rational $5/4$ also yields
$$
 \mathcal E^{40}(5/2)=(5/4)\mathcal E^{40}(2)\equiv80\equiv9\pmod{71}.
$$

## Interpolation on the four branches

Let $D$ be the cubic adjacency on the four branches of leaves and $N$ the $2968\times224$ incidence from all other leaves into them. By [the three-branch restriction proof](../moore57_nonlinear_20261227/SEVENTY-ONE.md#three-entire-branches), over $\mathbb F_{71}$ constants and the two adjacency eigenspaces of eigenvalues $7,-8$ are an orthogonal direct sum of dimensions $1,1729,1520$. To obstruct restriction of one eigenspace, there must be a nonzero vector $f$ supported on the four branches in the **other** eigenspace of eigenvalue $\lambda$. Indeed the orthogonal complement could include a constant part, but $(A-\lambda I)f$ vanishes at the root so that part is zero. This gives exactly
$$
 Df=\lambda f,\qquad Nf=0.
$$
The branch sums vanish automatically since their vector is a $\lambda$ eigenvector for $K_4$ whose eigenvalues are $3,-1$. The extension counts follow by subtracting 224 from the respective dimensions.

Use [the quadratic and histogram tests](../moore57_four_20261227/ABELIAN.md#three-tests-on-arbitrary-matchings) for both values of $\lambda$. The identity
$$
 N^tN=56I-D-D^2+(J_4-I_4)\otimes J_{56}
$$
and $56I-D-D^2=-(2\lambda+1)(D-\lambda I)-(D-\lambda I)^2$ imply for any integral lift $z$ of $f$
$$
 Q(f)=z^t(D-\lambda I)z/71\equiv0\pmod{71}.
$$
Indeed $Nz$, $(D-\lambda I)z$ and all four branch sums are divisible by 71. The value of $Q$ on the internal kernel is independent of lift.

For branches $i,j$ take their $56^2$ pairs and remove the direct matching and the two matchings via the other selected branches. Write $H_{ij}$ for the histogram of $f(u)+f(v)$ on the remaining 2,968 pairs. Each pair occurs at exactly one exterior leaf, so
$$
 H_{ij}(s)=H_{kl}(-s) \qquad (ij\mid kl\text{ a pairing}). \tag{1}
$$
Half the $\ell^1$ distance between these integer histograms bounds the number of failed exterior rows from below.

## Exact search and its scope

Use binary coefficients in the basis $1,t,t^2$. Number the determinant-one matrices lexicographically from 0 to 503 by their four entries in row order. Add $504i$ for exponent $i$ of $\sigma$. Label via the three matchings out of branch 0 so they become identities, leaving right actions $x,y,z$ on $12,13,23$. The four triangle and three quadrilateral tests are exactly the requirement that
$$
 x,\ y,\ z,\ x^{-1}y,\ yz^{-1},\ xz,\ xzy^{-1}
$$
be derangements on $\Omega$. A fixed point would lift the corresponding circuit to a forbidden short cycle. The derangements consist of 63 elements of order two, 504 of order six and 216 of order seven.

First enumerate $x$ up to conjugacy in $L$, then $y$ under the stabilizer of $x$, then $z$ under the joint stabilizer. For each of the 24 permutations of the branches normalize again by taking directed triangle products at the new first branch. Keep the least simultaneous conjugate across all these choices. All moves preserve the internal tests. This counts charts under the stated changes of labels, which need not classify unlabeled graphs. Orbit sizes give 25,500,312 admissible ordered triples, 16,898 conjugacy classes and 752 classes after branch permutations.

The following entries count the latter classes. The columns after the total give the nonzero nullities of the internal matrices, with repetition indicated by a multiplier. The group order is $m=|\langle x,y,z\rangle|$.

| $m$ | Total | $\ker(D-7I)$ | $\ker(D+8I)$ |
|---:|---:|---:|---:|
| 7 | 2 | — | 16 |
| 8 | 1 | — | — |
| 14 | 5 | — | 8 |
| 24 | 2 | — | — |
| 42 | 5 | — | — |
| 56 | 46 | — | $15\times2,\ 14$ |
| 168 | 38 | — | $2\times3,\ 3\times4$ |
| 504 | 53 | $7\times1,\ 2,\ 3$ | $4\times1$ |
| 1512 | 600 | $25\times1,\ 2$ | $23\times1,\ 2\times2$ |

For dimension at most four the checker computes a basis by elimination, normalizes each nonzero coefficient vector to first nonzero entry one, keeps the zeros of $Q$, then tests (1). For $\lambda=7$ just two charts reach the histogram test. The triple $(3,11,127)$ has 72 candidate lines, each costing at least 201 failed exterior rows. The triple $(504,525,1237)$ has one candidate costing 586 rows. This settles $-8$ interpolation. For $\lambda=-8$ every such line fails by at least 185 rows, leaving three charts of higher dimension.

## Two large kernels by moments of seventh powers

**PROVED with FINITE-EXACT coefficients.** The triples $(0,3,59)$ and $(3,83,220)$ have respective orders $m=14,7$ and nullities $8,16$ at $\lambda=-8$. The point stabilizer in $L$ has order 27, coprime to both $m$, so the actions are free. The cover splits into $c=56/m$ identical components. In each component the kernel has dimension two.

Choose the two zeros $U,W$ of the component quadratic on the projective line, normalized as in the checker. On component $h$ write $f=A_hU+B_hW$ and put $w_h=A_hB_h$. The form is $8\sum_h w_h$ at $m=14$ and $21\sum_h w_h$ at $m=7$, since the components are disjoint and the two directions are isotropic. Thus $\sum w_h=0$.

Here are precise details of the small coefficient test. Write $M_i(d)=\sum_{u\in i}f(u)^d$. The $d$th moment over a full pair list is
$$
 56(M_i(d)+M_j(d))+\sum_{a=1}^{d-1}\binom da M_i(a)M_j(d-a).
$$
Subtract the omitted pair moment and take the difference of complementary lists with sign $(-1)^d$ as in (1). Call the three resulting coefficients of $A^{d-j}B^j$ from **one component**, omitting the displayed products of lower moments, $C(d,j)$. The pairs removed are all internal to a component. The checker expands both the branch powers and the omitted pair powers using
$$
 [A^{d-j}B^j](Ax+By)^d=\binom dj x^{d-j}y^j .
$$
For $1\le d\le19$ the coefficients of each of those powers summed over its list vanish unless $7\mid d-2j$. The same test holds for $j=0,d$ through degree 56. This is the only seventh-root cancellation used.

For $d=2k\le12$ only $j=k$ occurs. By induction the lower products vanish. Indeed any nonzero odd term needs degree at least seven, so two would need at least fourteen, and the earlier even moments vanish by the previous power sums. The first entries of $C(2k,k)$ starting at $k=2$ are $69,53,7$ for $m=14$ and $32,21,37,67,10$ for $m=7$. Hence
$$
 \sum_h w_h^k=0\qquad (1\le k\le4\text{ or }6,\text{ respectively}).
$$
With four components Newton's identities already give $w_h=0$ for every $h$.

For eight components Newton's identities give $\prod_h(X-w_h)=X^8+aX+b$. The checker tries all $71^2$ pairs $a,b$. Apart from $X^8$, the only completely split polynomials have $b=0$ and $-a$ a nonzero seventh power, giving one zero and a coset of the seven roots of unity. A nonzero repeated root has multiplicity exactly two by the second derivative, and a repeated zero requires $a=b=0$.

Exclude that coset by taking degrees $7+2j$ for $0\le j\le6$. Every lower product vanishes since the odd degree in it is at least seven if nonzero and the even degree is at most twelve. The only monomials are $A^7 w^j$ and $B^7 w^j$. The first two rows of the two coefficient columns have determinants
$$
 42,\ 4,\ 40,\ 69,\ 32,\ 53,\ 21.
$$
Thus $\sum_h A_h^7 w_h^j=\sum_h B_h^7 w_h^j=0$ for all these $j$. At $j=1,\dots,6$ the six rows on the seven nonzero $w_h$ have rank six by Vandermonde, with the constant vector as kernel. Consequently $A_h^7$ is constant and nonzero there, as is $B_h^7$. The equation at $j=0$ forces both amplitudes nonzero on the remaining component too, contradicting its zero product.

Finally all $w_h=0$, so at most one amplitude is active in each component. For eight components use degrees $7k$ with $1\le k\le8$. The first two rows for $C(7k,0),C(7k,7k)$ have determinants
$$
 42,\ 3,\ 45,\ 17,\ 61,\ 59,\ 24,\ 55.
$$
By induction all lower branch moments vanish, since only multiples of seven can contribute and each earlier pair of power sums vanished. Hence the first eight power sums of both $A_h^7$ and $B_h^7$ vanish. Newton's identities force all amplitudes zero.

For four components the pure coefficients of $B^{7k}$ in each branch moment and in $C$ are $46^k$ times those of $A^{7k}$ for $1\le k\le4$. The first entries of $C(7k,0)$ are $48,70,63,52$. The same induction therefore kills the first four power sums of $A_h^7+46B_h^7$, since at most one term is active. Again all amplitudes vanish. This completes the two exclusions without a search through the high-dimensional projective spaces.

## Boundary and reproduction

**OPEN in this calculation.** The only remaining internal chart for a possible obstruction to $7$ interpolation is $(0,15,51)$ of order 56 and nullity 14 at $-8$. Its action is regular by coprimality with 27. The three matrices are
$$
 \begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 \begin{pmatrix}0&2\\5&7\end{pmatrix},\quad
 \begin{pmatrix}0&7\\4&3\end{pmatrix}
$$
in the binary notation above. The [Fano character test](FANO.md) further restricts this case to at least five active positions. No obstruction or occurrence in a graph is asserted.

Run `python3 -B check_digits.py` in this directory with Python 3.9 or later and assertions enabled. The [checker](check_digits.py) uses only exact integer operations and standard library modules. Its [recorded output](check_digits.out) includes the nullity table, every nonempty small projective search after the quadratic test, and the coefficients needed in the moment proof.
