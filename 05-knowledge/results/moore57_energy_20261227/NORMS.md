# Norm tripling, the 1,596 matching positions and a distance bound

**PROVED conditional on a degree-57 Moore graph, using a FINITE-EXACT inequality check.** Fix the root, label the 57 branches, and compare any two completions of this same tree. Allow the leaves within each branch to be relabeled independently to maximize agreement. Either they agree exactly, or at least **1,597 old edges have to be replaced**. This is a bound after minimization over labels. A single transposition of named leaves can still cost just 112 before minimization.

The arithmetic below gives a reason to try the budget 1,596. There are 1,596 unordered pairs of branches. The prime 1,597 is also $F_{17}$ and supports the first joint period of two norm tests. The distance proof is independent of its primality. Neither sharpness nor existence is asserted.

## One moved neighbor forces many changes elsewhere

The [fixed-tree trade argument](../moore57_trade_and_transversal_20261207/TRADE-GAP.md) supplies the starting inequality. Call the old and new leaf graphs $G,H$ and use the alignment minimizing $D=|E(G)\setminus E(H)|$. For a leaf $x$ put
$$
 d_x=|N_G(x)\setminus N_H(x)|,\quad W=\{x:d_x>0\},\quad
 m=|W|,\quad r_x=|N_G(x)\cap W|.
$$
The neighborhoods here consist of the 56 leaf contacts, omitting the parent. Every edge that changes has both ends in $W$. Thus $r_x$ is the same in the two graphs. Call $x\in W$ full when $r_x=56$ and let $k$ count full leaves. Put $n=\#\{x:d_x=1\}$.

For a removed edge $xy$ one has
$$
 d_x+r_y\ge57. \tag{1}
$$
Indeed each unchanged leaf neighbor $t$ of $y$ gives an old two-step path $x,y,t$. It must acquire a new midpoint from among the added neighbors of $x$ because the edges at $t$ are unchanged. The replacement neighbor of $x$ in the branch of $y$ cannot serve, as it already shares the parent of $y$. Each other added neighbor can serve at most once, or it would share two old midpoints with $y$. The same argument holds for an added edge with $G,H$ exchanged.

For $d_x=1$, write $y\to z$ for the old and new neighbors of $x$ in the one changed branch. They are both full by (1). Among all such $x$ the relation $y\to z$ is a partial bijection within each branch. In fact if two leaves have the same old $y$, they lie on distinct branches and have no other common old neighbor. They stay nonadjacent and must have a common new neighbor. The only possibility is the same $z$ since their other contacts are unchanged and lie outside the changed branch. Reverse the comparison to get injectivity.

Extend this partial bijection to a permutation on the full leaves of each branch, one branch at a time. In a branch with $k_i$ full leaves and $n_i$ incident transitions of this kind, this relabeling can restore all $n_i$ contacts. It changes only a set of $56k_i$ contacts, at least $n_i$ of which currently disagree. Local optimality therefore requires $n_i\le56k_i-n_i$. Summing gives
$$
 n\le28k. \tag{2}
$$

There is a second constraint which charges the repairs at other vertices. For two labels $y,z$ on the same branch put $f_{yz}=|N_G(y)\cap N_H(z)|$. Its matrix has all row and column sums 56. Comparing with the transposition of $y,z$ gives
$$
 f_{yz}\le f_{yz}+f_{zy}\le f_{yy}+f_{zz}\le112-2 f_{yz},
$$
so $f_{yz}\le37$ if $y\ne z$.

Suppose $a_y$ leaves of changed degree one use $y\to z$. At least 19 leaves $t$ are in $N_G(y)\setminus N_H(z)$. **Each such $t$ has $d_t\ge a_y$.** For any of those $a_y$ leaves $x$, the old midpoint from $x$ to $t$ is $y$. The two leaves are distinct, lie on different branches and remain nonadjacent. The new midpoint cannot be $z$, so it belongs to $N_G(x)\setminus\{y\}$. Its edge to $t$ must be new. For different $x$ these midpoint sets are disjoint by the absence of quadrilaterals through $y$.

For $j\ge2$ let $s_j=\#\{y:a_y\ge j\}$. Select 19 such $t$ for each of these $y$. Any two selected lists have intersection at most one, being contained in old neighborhoods. By Cauchy–Schwarz their union has size at least $361s_j/(18+s_j)$, counting multiplicities and their squares. Since $s_j\le k$ and $\sum_{j\ge2}s_j\ge n-k$, summing the layers gives
$$
 2D-m=\sum_{t\in W}(d_t-1)\ \ge\ \frac{361(n-k)}{18+k}. \tag{3}
$$

## The exact support test

Suppose $0<D\le1596$. For each possible $m=1,\ldots,3192$ define
$$
 B=\min(3192,\lfloor\sqrt{m^2(m-1)}\rfloor).
$$
Then $2D\le B$ because $d_x\le r_x$ and $\sum_{x\in W}r_x^2\le m(m-1)$. The latter counts direct and two-step ordered pairs inside $W$, all distinct by girth.

Let $T_s$ be an upper bound for the number of $x\in W$ with $r_x\ge s$. If there are $t$ such vertices, choose $s$ old neighbors in $W$ per vertex. Pairwise intersections have size at most one. The union bound with pair corrections and Cauchy–Schwarz give
$$
 ts-\binom t2\le m,\qquad t s^2\le m(s+t-1).
$$
Use the largest $0\le t\le m$ allowed by these inequalities. When $s^2\le m$ the checker simply uses $T_s=m$, which also suffices.

Set $f=3192-m$. The $f$ untouched vertices have at least $3136f/(55+f)$ distinct leaf neighbors by the same Cauchy–Schwarz argument. None of those is full. This gives the upper bound on $k$ below. For the lower bound, at most $B-m$ leaves have $d_x\ge2$, and together they account for at most $2(B-m)$ removed incidences. A nonfull leaf of changed degree one has to touch one of those incidences, by (1) in the reverse direction along the removed edge. Therefore
$$
 4m-3B\le k\le\min\left(T_{56},3192-\left\lceil\frac{3136f}{55+f}\right\rceil\right). \tag{4}
$$

For $2\le d_x\le q$ all removed neighbors have $r_y\ge57-q$. Two of them determine $x$ uniquely by the absence of a quadrilateral. Thus there are at most $\binom{T_{57-q}}2$ such $x$. Summing the counts of $d_x\ge j$ gives
$$
 B\ge m+(m-n)+\sum_{q=2}^{55}\max\left(0,m-n-\binom{T_{57-q}}2\right). \tag{5}
$$
Finally outside the set with $r_x\ge54$, every vertex with $d_x\le3$ can charge **both** ends of its removed edges by (1). These charges are disjoint and use no incidence at another vertex outside the set. Vertices outside with $d_x\ge4$ charge only their own ends. This yields
$$
 B\ge4(m-T_{54})-2n. \tag{6}
$$

The [integer checker](check_norms.py) uses the largest possible $k$ in (4), then the upper bound on $n$ from $m$, (2) and (3), weakening the lower bounds in (5) and (6). The initial budget kills one size, (4) eliminates 750 more, (5) eliminates 2,035 and (6) another 405. Only $m=3192$ remains. In this case $2D=3192$ and all leaves have changed degree one.

## Why a perfect matching trade cannot finish the test

Write the two leaf adjacencies as $L+P,L+Q$ with $P,Q$ the removed and added perfect matching matrices. They have square $I$. Subtracting the Moore equations gives
$$
 (2L+I)(P-Q)+(P-Q)(2L+I)=0.
$$
Hence $L$ commutes with $(P-Q)^2=2I-PQ-QP$. Both $P,Q$ commute with it as well. Now $PQ$ preserves each branch because at each leaf the removed and added contacts are in the same branch. Thus $PQ+QP$ is block diagonal and commutes with the original leaf adjacency.

Any such matrix must have each diagonal block of the form $aI+bJ$. Indeed each matching intertwines its two endpoint blocks, so a block commutes with all closed transports at that branch. The [rooted transport theorem](../moore57_eleven_20261227/HOLONOMY.md) gives double transitivity. But $PQ+QP$ has zero diagonal, row sum two and at most two occupied slots per row. This is impossible. The distance bound follows.

## Which branches of the ternary tree triple an Eisenstein norm?

**PROVED.** The [older Pell classification](../moore_chanpak_primitive_pell_20261207/README.md#2-two-pell-rails-and-the-exact-19-fork) describes tripling on the consecutive-parameter ray. Here is the classification for **every ancestor and descendant** in the primitive Pythagorean tree, including the second path which first appears at the parameter 71.

For coprime $u>v>0$ of opposite parity use
$$
 E=u^2-uv+v^2,\qquad G=u^2+v^2,\qquad E'=u^2+uv+v^2 .
$$
The Gaussian reading is the hypotenuse with legs $u^2-v^2,2uv$. The [synchronized halves](../half_trace_moore_comparison_projector_20261209/README.md#1-just-halves-is-an-index-two-completion-not-arbitrary-halving) $a=(u+v)/2,b=(u-v)/2$ give $E=a^2+3b^2$, $G=2(a^2+b^2)$, $E'=3a^2+b^2$. The three norms form an arithmetic progression. The primitive tree has root $(2,1)$ and children
$$
 L(u,v)=(2u-v,u),\quad M(u,v)=(2u+v,u),\quad R(u,v)=(u+2v,v).
$$
These preserve primitivity. The ratio intervals $(1,2),(2,3),(3,\infty)$ distinguish the children and the inverse decreases $u$. Ratio 2 is the root and ratio 3 violates parity.

Write
$$
 \alpha=2+\sqrt3,\qquad \alpha^n=K_n+h_n\sqrt3,\qquad
 c_n=K_n+3h_n=K_{n+1}-K_n=h_{n+1}+h_n,\quad u_n=(c_n+1)/2.
$$
Exactly the following nonempty paths triple $E$.

* For every $n\ge1$, start at $(u_n,u_n-1)$ and take $L^{K_n}$.
* For every $n\equiv3\bmod4$, $n>0$, start at $(u_n,1)$ and take $R^{K_n/2}$.

Both increase the first parameter by $K_n$. The second path reflects $v\leftrightarrow u-v$ at both ends, preserving $E$ but changing $G$.

**Proof.** Every letter increases $E$. A middle letter alone exceeds tripling by $2v(3u-v)$. A right letter applied after a left one more than triples since $E(R)-3E=2u(3v-u)$ and the left output has ratio below two. A left letter after a right one gives $E(LR)-3E=12uv+4v^2$. Only pure powers survive.

For $L^j$ put $x=(u+v)/(u-v)$ and $k=j$. For $R^j$ put $x=(2u-v)/v$ and $k=2j$. In either case $E$ is a fixed positive factor times $x^2+3$ and the new coordinate is $x+2k$. Tripling becomes
$$
 (x-k)^2=3(k^2-1).
$$
The rational square root is integral and divisible by three. Since $x>1$ this forces $k^2-3h^2=1$, $x=k+3h$ with $h>0$. These are precisely the listed powers of $\alpha$, by descent multiplying by $2-\sqrt3$. The integer $x$ is odd by parity of $k,h$. Hence $u-v=1$ in the left case and $v=1$ in the right case by coprimality. The right case needs $K_n$ even and $u_n$ even. The first holds exactly at odd $n$ and the sequence $c_n\bmod4$ repeats $1,1,3,3$, giving the stated condition.

| $n$ | $c_n$ | $K_n$ | $E$ to $3E$ | Available paths |
|---:|---:|---:|---:|---|
| 1 | 5 | 2 | $7\to21$ | $L^2$ |
| 2 | 19 | 7 | $91\to273$ | $L^7$ |
| 3 | 71 | 26 | $1261\to3783$ | $L^{26},R^{13}$ |
| 4 | 265 | 97 | $17557\to52671$ | $L^{97}$ |

On the left $E=K_nK_{n+1}/2$ and $G=2E-1=K_{2n+1}/2$ by the Pell multiplication law. This gives the [odd parent](../moore57_projection_20261227/RESISTANCE.md#which-contraction) $(G+1)/2=E$ precisely when $u-v=1$. Thus the first tripling gives the two deleted tournament heights and the two pairs of children $13,15$ and $41,43$. In general $(2E+1)^2-(2E-1)^2=8E$. The two gaps are 56 and 168. A norm path need not correspond to a sequence of induced tournament edits. The [earlier witness table](../moore_chanpak_primitive_pell_20261207/README.md#3-tournament-equalities-not-just-a-numeral-analogy) includes actual tournaments at 91 and 1261.

The doubled path first occurs with $(K_3,h_3)=(26,15)$ and $(K_4,h_4)=(97,56)$. This is the **only** positive $n$ with $h_n^2=4h_{n+1}+1$, the centered Moore equation at degree $h_{n+1}+1$. Check the first three indices, then $h_n\ge56$ and $h_{n+1}\le4h_n$. The Pell step itself is the fifth step of the [determinant-one map](../moore57_projection_20261227/VORTEX.md#a-lift-of-the-three-vortex-operations) after rescaling by the diagonal matrix below.
$$
 \begin{pmatrix}2&3\\1&2\end{pmatrix}
 =\operatorname{diag}(1,2)\,S^5\,\operatorname{diag}(1,1/2)\pmod{71}.
$$
Its eigenvalue $2+28=30$ equals $4^5=(2/3)^4$ there. This conjugacy singles out 71 among odd primes. The upper right entry of every power of $S$ is 225 times the lower left, so the equality forces $225=12$ in the field. The other candidate 3 fails on the diagonal.

## The signed triple and the two observed residues

The [ordered Pollock chart](../riemann_pollock_petersen_square_overlap_signed_triple_atlas_20261211.md#the-archived-signed-triples-in-a-single-flagged-chart) on $(v,-u-v,u)$ reads $(v-u,u+v,2(v-u)-(u+v))$. On the left path this is $(-1,c_n,-2-c_n)$. Its squares form an arithmetic progression exactly when $(c_n-5)(c_n+1)=0$. Only the first positive level gives $(-1,5,-7)$. In particular the final absolute value equals $E$ there. The signs record an orientation. The [actual Collatz relay](../riemann_chan_pak_signed_gap_two_three_to_five_relay_20261211.md#the-exact-signed-seam) exchanges $-5,-7$ under accelerated plus, or $5,7$ under accelerated minus.

At the first level the two Eisenstein norms are 7 and 19. Their scaled residues persist simultaneously throughout an exactly specified subsequence. Put $m=2n+1$. Then
$$
 \begin{aligned}
 24E &=6c_n^2+18\equiv168=-32\pmod{200},\\
 24E'&=18c_n^2+6\equiv456=-144\pmod{600}
 \end{aligned}
 \quad\Longleftrightarrow\quad 5\mid c_n
 \quad\Longleftrightarrow\quad 3\mid m .
$$
Each congruence separately says $100\mid c_n^2-25$, equivalent to $5\mid c_n$ for odd $c_n$. The recurrence $c_{n+2}=4c_{n+1}-c_n$ repeats $1,0,4$ modulo five. Index tripling has an actual cubic action $c_{3n+1}=c_n(2c_n^2+3)$, obtained by factoring the geometric sum
$$
 c_n=\sum_{i=-n}^n\alpha^i=\alpha^{-n}\frac{\alpha^m-1}{\alpha-1}.
$$

Among the Fermat numbers only 5 can divide any $c_n$. Three never divides $c_n$. For $j\ge2$, $2^{2^j}+1$ is 2 modulo three, so has a prime factor $p\equiv2\bmod3$. In $\mathbb F_p$, $z=2^{2^{j-2}}$ satisfies $z^4=-1$, so $-1$ and $2=(z+z^{-1})^2$ are squares. Since $p$ has no nontrivial cube roots of unity, $-3$ and hence 3 are nonsquares. In the quadratic extension $(1+\sqrt3)/\sqrt2$ has square $\alpha$ and norm $-1$. Thus $\alpha^{(p+1)/2}=-1$, giving even order. It cannot divide the odd exponent $m$ required by the geometric sum.

## Primitive primes and an actual quadratic map

For $p\ge5$ choose either square root of 3 in the field of $p^2$ elements. Changing it inverts $\alpha$ and leaves its order unchanged. This order divides $p-1$ or $p+1$ according as 3 is a square or nonsquare in the prime field. There are two distinct clocks,
$$
 p\mid c_n\ \Longleftrightarrow\ \alpha^m=1,\qquad
 p\mid K_m\ \Longleftrightarrow\ \alpha^{2m}=-1.
$$

**Primitive-divisor result.** For every odd $m\ge3$ there is a prime factor of $c_{(m-1)/2}$ at which $\alpha$ has order exactly $m$, and a prime factor of $K_m/2$ at which it has order exactly $4m$.

Here is a direct proof. For odd $d$ use either sequence $A_d=c_{(d-1)/2}$ or $A_d=K_d/2$. They are positive integers prime to six, by the recurrence modulo three and four. Any prime $p$ in the sequence first occurs at an odd index $a$, with order $a$ or $4a$ respectively, and recurs exactly at odd multiples of $a$. Also
$$
 v_p(A_{at})=v_p(A_a)+v_p(t)\quad(t\text{ odd}).
$$
Indeed in $\mathbb Z[\sqrt3]$ the order of divisibility by $p$ of $\alpha^a-1$ or $-\alpha^{2a}-1$ equals that of $A_a$ by the displayed formulas, since $\alpha-1$ has norm $-2$. For $1+w$ congruent to one, raising to a power prime to $p$ preserves the divisibility of $w$, and raising to $p$ gains exactly one digit by the binomial expansion. This proves the valuation formula.

Consequently $\prod_{d\mid m} A_d^{\mu(m/d)}$ is integral. Each older prime occurs only if $m/a$ is a positive power of $p$, in which case its exponent is one, by cancellation over divisors. In the absence of a new prime the product is at most $m$.

For the first sequence the same product is
$$
 \alpha^{\varphi(m)/2}\prod_{d\mid m}(1-\alpha^{-d})^{\mu(m/d)}
 \ \ge\ \alpha^{\varphi(m)/2}\left(1-\frac1{\alpha-1}\right).
$$
For the second, $K_d/2=\alpha^d(1+\alpha^{-2d})/4$, so the same lower bound works with exponent $\varphi(m)$, using $1/(1+x)\ge1-x$. For odd $m\ge7$ we have $\varphi(m)\ge2\sqrt m$ by multiplying the factors $p^{e-2}(p-1)^2$ of $\varphi(m)^2/m$. A prime at least seven suffices, and for factors three and five alone the first possibilities are nine, fifteen and twenty-five. The lower bound exceeds $m$ since $(1-1/(\alpha-1))\alpha^x>x^2$ at $x=2$ and the ratio increases thereafter. The two smaller indices give $(5,13)$ and $(19,181)$ directly.

The quadratic map is $f(z)=z^2-2$. Its parameter $-2$ belongs to the Mandelbrot set by $0\mapsto-2\mapsto2\mapsto2$. Its complex filled Julia set is exactly the connected interval $[-2,2]$, since writing $z=w+w^{-1}$ gives $f(z)=w^2+w^{-2}$, and unless $|w|=1$ the orbit escapes. **The Pell start 4 lies outside that interval.** The identity giving the arithmetic dynamics is
$$
 f^j(4)=2K_{2^j}.
$$
At a prime of order $4m$ from the second sequence this orbit has exact preperiod two and then period the least positive $b$ with $2^b=\pm1\bmod m$. Indeed two traces agree exactly when their arguments agree or are inverses. The first two doublings remove the factor four in the order. This argument uses the explicit trace map. Connectedness by itself would not imply a primitive-prime assertion.

## Why the periods can be 168 and 456

The following extra test is specified explicitly. Take each of the two first Eisenstein readings $\ell=7,19$ as an order for the Pell unit. Their geometric sums $c_{(\ell-1)/2}$ are primes $71,191861$, respectively, by trial division. Require that this prime divide $c_n$. Thus $\ell\mid m$. Require also the two residue conditions and the two tree paths. The entire test becomes
$$
 3\ell\mid m,\qquad m\equiv7\bmod8 .
$$
For 7 this is $m\equiv63\bmod168$. For 19 it is $m\equiv399\bmod456$. Together they give
$$
 m\equiv399\pmod{3192},\qquad
 3192=\operatorname{lcm}(168,456)=57\cdot56 .
$$
The extra order conditions are essential. The two original residues alone have period three in $n$.

At the first two relevant odd indices the primitive-prime and dynamical readings are concrete.

| $m$ | Prime divisor of $K_m/2$ | Order of $\alpha$ | Preperiod of 4 | Period of 4 |
|---:|---:|---:|---:|---:|
| 63 | 24697 | 252 | 2 | 6 |
| 399 | 1597 | 1596 | 2 | 18 |

These periods agree with the [two doubling periods at 63](../moore57_projection_20261227/DOUBLING.md#the-signed-triple-as-a-lifted-orbit). In particular at the joint index the order is the number of unordered pairs of branches. The first prime possible in the split case is attained. In fact
$$
 1597=40^2-3=42^2-4\cdot42+1=F_{17},
$$
so one choice of $\alpha$ is literally 42, the center between 41 and 43. Its powers at $1596/q$ for $q=2,3,7,19$ are $1596,222,1137,173$, respectively.

## What these phases mean for a graph

Label the branches by $\mathbb Z/57$. Label the unordered pair with midpoint $t\bmod57$ and half-distance $1+(t\bmod28)$ by $42^t\bmod1597$. This is a bijection by coprimality. Lift to directed edges by taking $t\bmod3192$ and negating the half-distance whenever $t\bmod56$ is in the upper half. Adding 1,596 reverses direction. The quadratic trace dynamics doubles exponents before identifying inverses. It therefore loses orientation information. Even $x\mapsto x^2$ on unordered labels identifies $x,-x$, two disjoint edges of the same midpoint whose half-distances differ by 14.

A shift of exponents by $s$ is induced by a permutation of branches **exactly when $28\mid s$**. The midpoint equation would force $\pi(i)+\pi(j)=i+j+2s$ for every distinct $i,j$, hence $\pi(i)=i+s$ by subtraction and odd order. This rotation preserves distances. Conversely a multiple of 28 changes only the midpoint and does give that rotation.

Take $s=1064$, so the induced branch rotation has order three and fixes no branch. For **any** bijections of the leaf slots covering that rotation, a Moore graph and its transported copy must differ by at least 1,597 removed edges. Indeed exact agreement even after relabeling would give a rooted automorphism covering the rotation. Its cube fixes all branches and therefore acts trivially, since its permutation on one branch would centralize the [full closed transport group](../moore57_eleven_20261227/HOLONOMY.md). But an order-three automorphism fixing just the root cannot exist. No vertex moves to an adjacent vertex by triangle-freeness. The trace on the 7-eigenspace is then $(8-65)/15$ from the projector $(A+8I-65J/3250)/15$ and the unique fixed vertex. This is impossible for a rational sum of roots of unity. The distance bound now applies. The cyclic coordinates are a way to specify the comparison, without imposing symmetry on a completion.

**Reproduction.** Run `python3 -B check_norms.py` with assertions enabled. The [checker](check_norms.py) exhausts the 3,192 possible support sizes at budget 1,596, checks the norm identities through 400 levels, explores every primitive start with $u\le100$ down to the tripling threshold, checks the indicated finite-field orbits and constructs all 3,192 directed labels. [Output](check_norms.out).
