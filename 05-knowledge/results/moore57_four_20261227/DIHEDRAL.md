# What it costs to mark a golden pentagon

**PROVED.** For the golden equations of degrees five and three, the ninety surjections with fibre sizes $1,2,2$ fall into exactly two arithmetic orbits. Pairing additive inverses about the marked singleton costs degree 30. The orbit of the consecutive-pair marking costs degree 60. Here cost means the degree of the smallest field over which the assignment is defined. The leading coefficient of just one interpolation polynomial remembers the full assignment. Both higher-degree equations have explicit radical solutions.

Three operations on the same small numbers matter here. The [address calculation](../moore57_nonlinear_20261227/ADDRESSES.md) supplies the three-cycle. The [Moore section](../moore57_nonlinear_20261227/TILINGS.md) supplies a marked pentagon and its two paired colours. The [golden quintic](../golden_quintic_recursive_colors_20261203/QUINTIC.md) supplies a specific arithmetic action. The [three-input barycentre](../../../research/torus-dihedral-quintic.md) computes a child on five labels. Below we compute the field needed to carry a whole marked assignment to the three roots of a different equation.

## Two readings of the powers of two

Label $2^i$ by $j=2-i$ modulo the size of the list. With three addresses the rotation $j\mapsto j+1$ reads $2\to8\to4\to2$. On the five addresses it reads
$$
 2\to32\to16\to8\to4\to2 .
$$
Deleting the two new sites gives the old rotation by first return. Both reflections $j\mapsto-j$ fix 4. The five-site reflection exchanges $2,8$ and $16,32$. The map retaining the old three addresses and sending $32\mapsto2,\ 16\mapsto8$ is
$$
 \pi(0)=0,\qquad \pi(1)=\pi(2)=1,\qquad
 \pi(-1)=\pi(-2)=-1.
$$
It commutes with the reflections. A rotation of order five cannot induce a rotation of order three. The nesting is of marked lists, with a first-return rule.

There is also a tower of dihedral actions. For $F_h=2^{2^h}+1$ the element 2 has order $m=2^{h+1}$ modulo $F_h$, since its half-power is $-1$. This works whether or not $F_h$ is prime. On its powers, doubling and inversion act by $j\mapsto j+1$ and $j\mapsto-j$ on $\mathbb Z/m$. In the next polygon, the square of the rotation and the same reflection restrict on the even sites to the old action. At $m=2$ reflection acts trivially. Thus the first five Fermat numbers give the five **orbit lengths** $2,4,8,16,32$. The sixth, divisible by 641, still gives length 64.

Let $r$ denote a cyclic shift of order $m$, $X=r+r^{-1}$, and $\mathcal A_m=\mathbb Q[X]$. This is the inversion-fixed part of the rational cyclic group algebra. Indeed
$$
 D_0=2,\quad D_1=X,\quad D_{n+1}=XD_n-D_{n-1}
 \quad\Longrightarrow\quad D_n(X)=r^n+r^{-n}.
$$
The paired basis has dimension $1+\lfloor m/2\rfloor$. Under doubling of $m$ the old $X$ embeds as $D_2(X)=X^2-2$ in the new algebra. In particular the spectra at four and eight map as follows.

| Old eigenvalue | New eigenvalues | Number |
|---:|---|---:|
| $-2$ | $0$ | 1 |
| $0$ | $\pm\sqrt2$ | 2 |
| $2$ | $\pm2$ | 2 |

The sign change fixes one and exchanges two pairs. This time the old three states are the orbits themselves. The rational algebras are $\mathbb Q^3$ and $\mathbb Q^3\times\mathbb Q(\sqrt2)$.

### The two missing Hamilton counts and a genuine transfer

The inverse affine readings $(7-5)/2=1$, $(21-5)/2=8$ use the [two omissions, THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). An independent occurrence of the eight comes directly from the [Chan–Pak slot substitution](../../../research/chan-pak-golden-quintic-twins.md). Its two ten-site boards count ordered path covers with a difference polynomial
$$
 \Delta(z)=2z(D_5(z)-z)=2z^2(z^2-1)(z^2-4).
$$
On the four-cycle algebra the difference vanishes. On the eight-cycle, put $e_\pm=(1\pm r^4)/2$. Then
$$
 \Delta(X)=-8e_-,\qquad e_+-\Delta(X)=e_++8e_- .
$$
Indeed $D_5(X)=r^4X$ and $e_- X^2=2e_-$. Thus the transfer separates **exactly** the two new eigenvalues $\pm\sqrt2$ from the older three. Giving the old sector unit weight and applying $2n+5$ produces $7e_++21e_-$. The unit weight is a normalization. These spectral values do not furnish tournaments with forbidden path counts.

In fact eight is unique. Over all cyclic shifts, just $m=8,12$ give a single distinct nonzero value of $\Delta(X)$, respectively $-8,-12$. Put $q=m/\gcd(2,m)$. The possible values of $X^2$ are $2+2\cos(2\pi j/q)$. If $q>6$, taking $j=1$ and $j=\lfloor(q-1)/2\rfloor$ puts one value strictly between 1 and 4 and another strictly between 0 and 1. The signs of the differences disagree. The same holds at $q=5$. At $q\le3$ the transfer vanishes. At $q=4,6$ the sole new squared values are 2 and 3 respectively.

## Which algebra comes from the Moore graphs?

Use $m=5$ and put $U=r+r^{-1}$, $V=r^2+r^{-2}$. The three unmarked displacement classes of the pentagon are identity, neighbours, diagonals. They give $\mathcal A_5\simeq\mathbb Q\times\mathbb Q(\sqrt5)$ since $U$ has minimal polynomial $(z-2)(z^2+z-1)$. Keeping directed displacements gives the five-dimensional algebra $\mathbb Q[C_5]$ with basis $r^j$. Its reflection has exactly the required two pairs and singleton. This refinement pairs $j,-j$ on forgetting direction, whereas $\pi$ retains a direction and forgets its magnitude.

Pass from the pentagon to the two matched pentagons of Petersen. The adjacency and first-rail mark are
$$
 P=\begin{pmatrix}U&I\\I&V\end{pmatrix},\qquad
 E=\begin{pmatrix}I&0\\0&0\end{pmatrix}.
$$
The off-diagonal block of $P^2+P$ is $I+U+V=J_5$. This identity already forces five sites for the same two-step construction on any cyclic rail, by the row sum. The diagonal blocks are $2I+J_5$, so $P^2+P=2I+J_{10}$. The two rail constants give eigenvalues 3 and 1, and zero trace forces $-2$ to occur. Consequently
$$
 \mathbb Q[P]\cong\mathbb Q^3,\qquad
 \mathbb Q[P,E]=M_2(\mathcal A_5).
$$
For the second equality, $EP(1-E)$ and $(1-E)PE$ are the off-diagonal matrix units, and $EPE$ puts $U$ at the first diagonal position. Marking an oriented cyclic shift on that rail further generates $M_2(\mathbb Q[C_5])$. Thus the plain cubic adjacency loses the golden field and one rail mark recovers it. The dyadic five-state algebra cannot substitute for it since neither $\mathbb Q$ nor $\mathbb Q(\sqrt2)$ contains a square root of 5.

## Golden equations in every degree

Use $D_n$ above as a polynomial. Put $\varphi=(1+\sqrt5)/2$ and define
$$
 f_n(X)=D_n(X)-3,\qquad
 u_n=\varphi^{2/n}>1,\qquad
 x_{n,j}=u_n\zeta_n^j+u_n^{-1}\zeta_n^{-j},
 \quad\zeta_n=\exp(2\pi i/n).
$$
These are the $n$ distinct roots, since the inputs have the same modulus greater than one and no two are mutual inverses. Let $K_n=\mathbb Q(x_{n,0})$ and $L_n$ be the splitting field. This extends the [quintic calculation](../golden_quintic_recursive_colors_20261203/QUINTIC.md), [septic calculation](../golden_septic_paley_pollock_20261203/README.md) and [iterated fifth inverse](../golden_quintic_ramified_transport_20261209/INVERSE_TOWER.md).

**Theorem.** For every $n\ge2$, $f_n$ is irreducible. On its labels the Galois group consists of the affine permutations $j\mapsto a j+b$ modulo $n$, with $a$ a unit. There is just one restriction, applicable exactly when $10\mid n$. In that case the condition is
$$
 (-1)^b=\chi_5(a),
$$
where $\chi_5$ is the quadratic character modulo 5. All these groups are metabelian. When $n\ge3$ the arithmetic group contains all rotations and reflections precisely when $10\nmid n$. Otherwise it allows only even shifts for the two slopes $\pm1$.

**Proof.** Write $B=\mathbb Q(\zeta_n,\sqrt5)$. This field is abelian since $\sqrt5=1+2(\zeta_5+\zeta_5^{-1})$. If $5\mid n$, the cyclotomic exponent $c$ sets the sign on $\sqrt5$ to $\epsilon=\chi_5(c)$. If $5\nmid n$ the sign is independent, by the Chinese remainder theorem in the cyclotomic field of order $5n$.

For an odd prime $p\mid n$, $\varphi$ has no $p$th root in $B$. Otherwise the positive root lies there since the corresponding roots of unity are available. Every conjugate of a real element in this abelian field is real. The positive root is therefore fixed over $\mathbb Q(\sqrt5)$ by uniqueness of a real odd root. But the quadratic field has no unit strictly between 1 and $\varphi$. Such a unit $w$ would have integral trace $w+1/w$ strictly between 2 and $\sqrt5$, or $w-1/w$ strictly between 0 and 1. A root here would be an algebraic integer unit. Nor can $\varphi$ be a square in $B$, since the conjugate $-1/\varphi$ is negative. For odd primes, a power obstruction for $\varphi^2$ is equivalent to one for $\varphi$ by Bézout.

If $n$ is odd, $u_n^n=\varphi^2$. If $n$ is even, $u_n^{n/2}=\varphi$. In either case write the equation as $u_n^d=w$. Then $[B(u_n):B]=d$. Indeed all $d$th roots of unity are present, so the group over $B$ acts by a subgroup of order $e\mid d$ of the rotations. If $e<d$, $u_n^e\in B$ makes $w$ a prime power in $B$ for some prime dividing $d/e$, contrary to the preceding paragraph.

Every automorphism of $B$ extends, with $u_n\mapsto\zeta_n^h u_n^\epsilon$. For odd $n$ every $h$ occurs. For even $n$, raising to $n/2$ requires $(-1)^h=\epsilon$ since conjugation sends $\varphi$ to $-1/\varphi$, and all $n/2$ permitted choices occur. This also proves normality. On labels the result is $a=\epsilon c$, $b=\epsilon h$. The map $c\mapsto\chi_5(c)c$ is an involution on units when $5\mid n$, because $\chi_5(-1)=1$. Thus the sole simultaneous constraint is the displayed one. Even there every $b$ occurs for some $a$, proving transitivity. The action on the roots is by definition the Galois group of their splitting field. Its commutator subgroup lies in the translations. This proves the theorem.

### An arithmetic tensor distinction at the first prime quartet

For coprime $a,b$, the roots at level $ab$ map bijectively to pairs of roots at levels $a,b$ by $(D_b,D_a)$, by the Chinese remainder theorem on labels. Hence
$$
 K_{ab}=K_aK_b\cong K_a\otimes_{\mathbb Q} K_b,\qquad L_{ab}=L_aL_b .
$$
Indeed any automorphism fixing the two projected roots fixes their unique lift, and the chosen-root degrees multiply. The splitting-field degrees instead give
$$
 L_a\cap L_b=
 \begin{cases}
 \mathbb Q(\sqrt5)&\text{if one index is even and the other divisible by 5},\\
 \mathbb Q&\text{otherwise}.
 \end{cases}
$$
The possible index two follows from the group orders. The common field is visible since $f_2=X^2-5$ and the quintic splitting field contains $\sqrt5$ by the [quintic calculation](../golden_quintic_recursive_colors_20261203/QUINTIC.md).

For $2,3,5,7$ this gives a degree-210 tensor of chosen roots but
$$
 L_{210}=L_{105}=L_3 L_5 L_7,\qquad [L_{210}:\mathbb Q]=6\cdot20\cdot42=5040 .
$$
Its group has order $7!$ and is solvable. For $N_r=\prod_{h<r}F_h=2^{2^r}-1$, the common part of $L_{2^r}$ and $L_{N_r}$ is exactly $\mathbb Q(\sqrt5)$ for every $r\ge2$. This applies to the first three and the first five Fermat numbers. No primality assumption on subsequent Fermat numbers is required.

## One scalar detects the whole marking

Write $x_j=x_{5,j}$ and $y_k=x_{3,k}$. For a map $h:\mathbb F_5\to\mathbb F_3$, let $P_h$ be the unique polynomial of degree at most four with $P_h(x_j)=y_{h(j)}$. Lagrange interpolation gives
$$
 c_h=[X^4]P_h(X)=\sum_{j\in\mathbb F_5}w_j y_{h(j)},\qquad w_j=1/f_5'(x_j).
$$

**Separation theorem.** The $240$ nonconstant functions give distinct nonzero $c_h$. More generally this holds with four replaced by $p-1$ for the golden equations of any two distinct odd prime degrees $p$ on the input and $q$ on the output.

Indeed the only rational relation on the $p$ weights is their sum zero. The sum vanishes by interpolating 1. The relation space is invariant under the cyclic translations. Over $\mathbb Q$ their action on the sum-zero complement is irreducible since $1+X+\cdots+X^{p-1}$ is irreducible by shifted Eisenstein. Any further relation would therefore make all weights zero. The same argument for the $q$ roots uses their zero sum. The two splitting fields are linearly disjoint by the theorem above. Consequently the only $L_q$ relation on the weights is still the constant vector. If $c_h=c_g$, the differences $y_{h(j)}-y_{g(j)}$ are all the same. Each nonzero difference determines the ordered pair uniquely by the rational relation just proved. Thus either $h=g$ or both maps are constant. Constants have coefficient zero.

There are $5\cdot3\binom42=90$ functions of fibre sizes $1,2,2$. Move the singleton to 0 in each alphabet by translations. The remaining four sites can be paired by negatives $\{1,-1\},\{2,-2\}$ or by one of the other two pairings. Multiplication by 2 interchanges the latter two. In particular “consecutive” names an orbit by one representative, since changing the step turns the pentagon into a pentagram. The independent cubic sign exchanges the two output names. The two orbits therefore have sizes 30 and 60. The action on a marking is by precomposition with the inverse input permutation and postcomposition with the output permutation. Lagrange interpolation intertwines this with the Galois action on the coefficient. By separation these are the exact algebraic degrees of $c_h$. In the 60-case, the signed fold $\pi$ at the start has stabilizer precisely simultaneous negation. This is complex conjugation, so $\mathbb Q(c_\pi)$ is the full real subfield $L_{15}\cap\mathbb R$. For the opposite-pair assignment, negation in the input alone already acts trivially on the assignment.

### Explicit solvable equations of degrees 30 and 60

Take the positive real branches $x=x_0$, $y=y_0$, and put
$$
 a=-2x^4+8x^2+3x-4,\qquad \delta=12-3y^2,\qquad Z=T-3ay.
$$
For $50c_h$, the two monic irreducible polynomials are the norms from $K_{15}=\mathbb Q(x,y)$ to $\mathbb Q$ of
$$
 \begin{array}{ll}
 Z^2-5a^2\delta &\text{opposite pairs},\\
 (Z^2+25x^2\delta)^2-500x^4\delta^2 &\text{consecutive pairs}.
 \end{array}
$$
The norm acts on the coefficients by multiplying the fifteen conjugate polynomials. In particular
$$
 50c_\pi=3ay-\sqrt{(25+10\sqrt5)x^2(3y^2-12)} .
$$

To check the formulas, write $z_j=u_5\zeta_5^j$. Differentiating the trace identity gives
$$
 w_j=\frac{z_j-z_j^{-1}}{5\sqrt5},\qquad
 25w_0=(x^2-4)(x^4-3x^2+1)=a .
$$
Let $b,c$ be 25 times the weight sums in the two nonsingleton fibres, in order $1,-1$. Then $b+c=-a$ and
$$
 50c_h=3ay+(b-c)(y_1-y_{-1}),\qquad (y_1-y_{-1})^2=\delta .
$$
For opposite pairs, $b,c$ are $a$ times the two nontrivial fifth-root traces, so $(b-c)^2=5a^2$. For the other pairings take the sum or difference of $\zeta_5-\zeta_5^{-1}$ and $\zeta_5^2-\zeta_5^{-2}$. Their squares after the indicated addition or subtraction are $-5\mp2\sqrt5$, giving $(b-c)^2=-(25\pm10\sqrt5)x^2$. For $\pi$, both $b-c$ and $y_1-y_{-1}$ have positive imaginary part and are purely imaginary. This fixes the sign. The norm polynomials have the required roots and degrees, so the orbit calculation proves irreducibility.

This is a procedure for a specified family. Take the indicated radicals, use the roots of unity to label the trace roots, assign the two pairs and interpolate. Permuting the assignment through its orbit gives every conjugate. It does not solve an arbitrary quintic by radicals.

## Reproduction and scope

**FINITE-EXACT.** Run `python3 -B check_dihedral.py | diff -u check_dihedral.out -` with assertions enabled. The checker tests the angle transfers at orders 2 through 128, the two address rotations and six Fermat orbit sizes, and enumerates affine constraints up to degree 128. At the split prime 15031 it compares the two norm formulas with all ninety indicated assignments and separates all 240 nonconstant assignments. This last check takes place in a prime field. The degree and irreducibility assertions follow from the characteristic-zero proofs.
