# Primitive right triangles carried by matched $K_{3,3}$ flows

**PROVED.** The Petersen-minus-one-vertex grid realizes infinitely many distinct primitive Pythagorean triples **without scaling their integer legs**. Two explicit infinite families pass through $(3,4,5)$ and $(15,112,113)$ respectively. The third possible sign choice for the same diagonal current magnitudes admits no rational right triangle. Infinitely many members of the first family fail the Petersen-to-$K_5$ contraction test at every scale.

The three Moore spectral triples behave differently as actual flow lengths.

| Ordered lengths (diagonal, grid, subdivided) | Matched $K_{3,3}$ | Petersen-to-$K_5$ with the first leg on spokes |
|---|---|---|
| $(3,4,5)$ | Unscaled integral | Impossible, $4^2-3^2=7$ |
| $(5,12,13)$ | Impossible at every scale by the 3-adic obstruction below | Impossible, $12^2-5^2=7\cdot17$ |
| $(15,112,113)$ | Unscaled integral | Impossible, $112^2-15^2=97\cdot127$ |

Here the Petersen contraction uses the inherited Gaussian criterion: for $a\le b$ it admits a common integral scale precisely when $b^2-a^2$ is a sum of two squares. The previous work gives the exact $(3,4,5)$ matched grid and an unscaled $(20,21,29)$ at the spoke exit. The sharp inequality below rules out the latter on the matched grid at every scale. [Petersen circulations and the two exits](../petersen_kuratowski_flow_triangles_20261128/README.md) · [Moore spectral triples](../moore_triples_branch_modes_20261202/README.md)

The unscaled grid at the degree-57 spectral shape is
\[
 Z=\begin{pmatrix}-10&57&-47\\-32&-5&37\\42&-52&10\end{pmatrix}.
\]
Its rows and columns sum to zero. Its diagonal, grid and lifted energies are $225,12544,12769$. Conditional on a degree-57 Moore graph, the [three-copy routing](CROSSING.md) multiplies each squared energy by nine. Each underlying edge is represented by three physical edges in each of three edge-disjoint copies. Thus this example gives physical lengths **$(45,336,339)$**. The same statement applies to every integral grid in the families below. The grid results are unconditional.

## Sharp bounds and a rational admission test

Orient the nine grid edges from the row side to the column side. Write $d_i=Z_{ii}$, $\sigma=\sum_i d_i$, $D=\sum_i d_i^2$ and $Q=\sum_{i,j}Z_{ij}^2$. Subdivision of the three diagonal edges contributes the bonus $D$ to the underlying energy $Q$. The symmetric part of a zero-row, zero-column matrix is uniquely determined by its diagonal. At $i\ne j$, with $k$ the remaining index, its entry is $d_k-\sigma/2$. The skew part of any such matrix has entries $+w/2$ on $01,12,20$ and $-w/2$ on the reverses. Consequently
\[
                  2Q=6D-\sigma^2+3w^2 .
\]
Conversely these formulas construct a circulation for every $d_0,d_1,d_2,w$ in $\mathbb Q$. The matrix is integral precisely when $d_i,w$ are integral and $w\equiv\sigma\bmod2$.

The sharp real range of $D/Q$ on nonzero flows is $[0,2/3]$. A pure skew flow attains zero. The inequality $\sigma^2\le3D$ gives the upper bound, attained exactly at $w=0$ and a nonzero constant diagonal. Varying the skew part continuously with diagonal fixed at a constant fills the interval up to zero. Both extremal shapes have rational representatives. The positive extremum has $D=3d_0^2$, which cannot be a nonzero rational square for rational $d_0$.

For a bonus on only $r=1,2,3$ matched diagonal entries, the sharp upper ratio is $(3+r)/9$. Indeed the minimum $Q$ for prescribed $d$ has matrix $M=3I-J/2$, where $J$ is the three-by-three all-ones matrix, and $M^{-1}=I/3+J/9$. The largest nonzero eigenvalue for the coordinate restriction is that of the corresponding principal $r$-by-$r$ block of $M^{-1}$, yielding the stated ratio. One extremizer has $w=0$ and $d_i=r+3$ on the marked entries and $r$ elsewhere. With nonnegative weights $\lambda_i$, the sharp ratio is the largest eigenvalue of $\operatorname{diag}(\lambda_i/3)+vv^\mathsf T/9$, $v_i=\sqrt{\lambda_i}$. In particular $2b^2\ge3a^2$ is necessary with all three marked, so $(20,21,29)$ fails the grid test since $882<1200$.

For positive rational target legs $a,b$, the following is a necessary and sufficient one-parameter arithmetic criterion for $D=a^2,\ Q=b^2$. Let $u,v$ range over rational projective parameters and take the rational coefficients $\sigma,w$ of
\[
 \sigma+w\sqrt3=(1+\sqrt3)(b-a\sqrt3)\frac{u+v\sqrt3}{u-v\sqrt3}.
\]
**Admission holds exactly when** some parameter gives
\[
        h=\frac{3a^2-\sigma^2}{6}=p^2+pr+r^2
        \qquad\text{for rational }p,r.
\]
Equivalently $h$ is zero or positive with every rational prime congruent to $2\bmod3$ of even valuation. This last test is per parameter. It is the Eisenstein norm criterion: the norm-Euclidean integers $\mathbb Z[\omega]$, $\omega^2+\omega+1=0$, have inert primes $2\bmod3$, split primes $1\bmod3$ and ramified prime 3. Clearing rational denominators preserves the parity test.

For the derivation, the required norm of $\sigma+w\sqrt3$ is $6a^2-2b^2$. The displayed initial factor has exactly this norm. Every rational norm-one element $\ell$ in $\mathbb Q(\sqrt3)$ equals $z/\bar z$, using $z=1+\ell$ unless $\ell=-1$, when $z=\sqrt3$ works. After subtracting the diagonal mean the three diagonal values are $p,r,-p-r$, whose total squared norm is $2(p^2+pr+r^2)$. This proves both directions and constructs all rational flow realizations. Clearing denominators converts rational admission into admission at a common integral scale.

## The prime-two and prime-three obstructions and the pentagon support

Let $(a,b,c)$ be primitive and suppose the integral matrix has $(D,Q)=(k^2a^2,k^2b^2)$ for some positive integer $k$. The parity and descent arguments in this section arose jointly with the Moore routing calculation. They show that every admitted primitive shape must satisfy
\[
                 a\equiv3\bmod6,\qquad b\equiv2\ \text{or}\ 4\bmod6 .
\]

Modulo two, the odd-current support is an even subgraph of the cubic $K_{3,3}$. Since only six sites are available it is empty, a square, or a hexagon. Its number of edges is $Q\bmod4$ modulo four. Six is impossible because an integer square is zero or one modulo four. If $k$ is even, $D\equiv0\bmod4$ forces zero odd diagonal entries, while every grid square meets the diagonal in one or two entries. Thus all entries are even, permitting division by two. At odd $k$ the support cannot be empty since $a,b$ are coprime. It is a square, so $b$ is even, $a$ is odd, and exactly one of its entries is diagonal.

There are six such squares, indexed by the ordered pair of **different** omitted row and column indices. Simultaneous permutations of rows and columns in the $(3,4,5)$ witness realize all six. The stretched matching edge turns each square into a pentagon in Petersen avoiding the deleted vertex. In the three-copy Moore routing the odd support of each such primitive integral grid becomes three edge-disjoint 15-cycles sharing their corresponding branch heads. An even common current multiplier clears the odd support, which is why stripping powers of two matters for this observation.

For the separate 3-adic obstruction suppose $3\mid b$ and $3\nmid a$. If $3\mid k$, reduce $2k^2 b^2=6k^2a^2-\sigma^2+3w^2$ first modulo three, then nine, to obtain $3\mid\sigma,w$. Modulo 27 the same equation now forces $9\mid\sigma$. Since $D\equiv0\bmod9$, either all $d_i$ vanish modulo three or all three are nonzero. In the latter case their sum zero modulo three forces them to have one common residue $u=\pm1$. Write $d_i=u+3v_i$. Reducing $D$ modulo nine gives $\sum v_i\equiv u\bmod3$, which would imply $\sigma/3\equiv2u\not\equiv0\bmod3$. Therefore $3\mid d_i,w$ and all matrix entries divide by three. Repeat until $3\nmid k$. Now $\sigma\equiv0\bmod3$ but $D\equiv1\bmod3$. A zero-sum triple modulo three has squared norm zero or two, an impossibility. Exactly one leg of every primitive right triangle is divisible by three, so it must be the bonus leg $a$.

## Three sign choices with the same diagonal magnitudes

Fix the absolute diagonal values in proportions $2:1:2$, with diagonal norm normalized to one. Up to negation and permutation, the possible absolute traces are $h/3$ for $h=5,3,1$. Write $t=w/2$ in this normalized grid. Give the retained grid and lifted lengths the ratios $b/a,c/a$. They must satisfy
\[
          (b/a)^2=(54-h^2)/18+6t^2,\qquad
          (c/a)^2=1+(b/a)^2 .
\]
When $h=3$, multiplying the first identity by $2a^2$ gives $3(2at)^2=2b^2-5a^2$. For coprime primitive legs exactly one is divisible by three, so the right side is a 3-adic unit. A nonzero rational three times a square has odd 3-adic valuation. Thus this sign choice carries no positive rational right triangle.

For the other two choices set $e=3(54-h^2)$ and consider the nonsingular elliptic curve
\[
              E_h:\quad Y^2=X(X+54)(X-e).
\]
For the seed points $P_h$ below the three factors $X,X+54,X-e$ have rational square classes $6,6,1$, respectively.

| $h$ | $e$ | $P_h=(X,Y)$ | $v_2(X(2P_h))$ | Seed triangle |
|---:|---:|---|---:|---|
| 5 | 87 | $(96,360)$ | $-6$ | $(3,4,5)$ |
| 1 | 159 | $(75264/25,20274912/125)$ | $-10$ | $(15,112,113)$ |

Both points have infinite order by an elementary denominator argument. Write $Y^2=X^3+A X^2+B X$. The tangent formula gives
\[
 X(2P)=\frac{(X^2-B)^2}{4X(X^2+A X+B)}.
\]
For integer $A,B$ and $v_2(X)<0$ this decreases the valuation by two on every doubling. The seed double valuations in the table start the descent, producing infinitely many different points.

At a root $r=0,-54,e$, the square class of $X-r$ multiplies under addition of points away from the roots and the identity. Indeed for a nonvertical chord or tangent $Y=L(X)$, evaluating $X(X+54)(X-e)-L(X)^2$ at $r$ makes the product of the three factors $X_i-r$ equal $L(r)^2$. Reflection preserves $X$. No nonzero multiple of our infinite-order seed can be a two-torsion point. Doubling and adding $2P_h$ repeatedly now shows that every positive odd multiple has the same three square classes as $P_h$. Consequently
\[
       b/a=\sqrt{X/54},\qquad c/a=\sqrt{(X+54)/54},\qquad
       t=\sqrt{X-e}/18
\]
are rational and solve the two target equations. Distinct positive odd multiples give different $X$ since two points with the same $X$ differ only by sign. Taking coprime $a,b$ yields integer $c$ as well, since a rational number whose square is an integer is integral. At $h=5$ the point $3P_5$ gives the new primitive example
\[
                         (1331787,\ 2703316,\ 3013565).
\]

**Why the primitive currents are already integral.** Write $T=at$. Then $3(6T)^2=18b^2-(54-h^2)a^2$. For $h=1,5$, if $3\nmid a$ the right side is a 3-adic unit. Hence $a=3u$. Now $3(2T)^2=2b^2-(54-h^2)u^2$ is integral, so $2T\in\mathbb Z$ since 3 is squarefree. Modulo two this gives $2T\equiv u\equiv\sigma\bmod2$, where the actual diagonal is $(-2u,-u,-2u)$ for $h=5$ and $(-2u,-u,2u)$ for $h=1$. The integral reconstruction test supplies the required grid without scaling.

**Infinitely many shapes distinguish the two exits.** On $E_5$ use the positive odd multiples $125^j P_5$ for $j\ge0$. Repeated quintupling modulo 49 sends $P_5$ around the following six affine states:
\[
 (47,17),\ (40,11),\ (26,31),\ (47,32),\ (40,38),\ (26,18),\ (47,17).
\]
Two doublings followed by addition of the original point compute each step using only unit denominators modulo seven. Every third step has $X\equiv47\bmod49$, so $X-54\equiv42\bmod49$ has 7-adic valuation one. Since $(b^2-a^2)/a^2=(X-54)/54$, the integer $b^2-a^2$ has odd valuation at seven. The Gaussian norm criterion excludes this entire infinite grid family from spoke contraction at every common scale.

Run [triples_check.py](triples_check.py) with Python 3. It checks 2,401 integral matrices against the normal form, all three sharp partial-bonus examples, the six odd squares, the signed seed triples, the primitive reconstructions at the first five odd multiples in both elliptic families, and the six exact modular states.
