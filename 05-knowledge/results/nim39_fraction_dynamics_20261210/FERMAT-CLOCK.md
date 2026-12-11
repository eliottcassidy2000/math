# The initial five singleton prime births in a dyadic clock on the Berggren tree

**PROVED.** At each odd prime $p$, use the actual Euclid-address branches $A(x)=2-1/x$, $B(x)=2+1/x$, $C(x)=2+x$ on $\mathbf P^1(\mathbb F_p)$. Fold only equal children of the same parent. Supply the doubling observation $D(x)=2x$, extended by $D(\infty)=\infty$. At clock length $e$, ask whether $D^e$ carries the *set of distinct children* of every reachable address onto the children of its image. The exact return criterion is
$$
       D^e\{A(x),B(x),C(x)\}=\{A(D^ex),B(D^ex),C(D^ex)\}\quad\text{for all reachable }x
       \quad\Longleftrightarrow\quad p\mid 2^e-1.
$$
Indeed $C$ from the positive Euclid root 2 passes through every affine residue because adding two has order $p$. Applying $A$ at zero reaches $\infty$. The folded child set at infinity is $\{2,\infty\}$. Its only finite child requires $2^{e+1}=2$. Conversely, at a returning prime $D^e$ is already the identity on every address. This tests an actual reachable sibling set, and does not require retaining branch names.

Let $S_j$ be the returning odd primes at $e=2^j$, $j\ge0$. Then $S_0$ is empty, and the distinct primes born at stage $j\ge1$ are exactly the prime divisors of $F_{j-1}=2^{2^{j-1}}+1$. The factorization of $2^{2^j}-1$ into the first $j$ Fermat numbers and their pairwise coprimality give this equality. Equivalently every new prime has multiplicative order of two exactly $2^j$. The consecutive stages adding a **single** new prime are initially

| Clock length | New prime |
|---:|---:|
| 2 | 3 |
| 4 | 5 |
| 8 | 17 |
| 16 | 257 |
| 32 | 65537 |

At clock length 64, $F_5=641\cdot6700417$ adds two distinct primes. Hence the maximal initial sequence of singleton births has length exactly **five**. This statement needs no conjecture about subsequent Fermat numbers. The doubling clock and the singleton-birth condition are specified parts of the construction. The proof singles out these prime levels of the folded Pythagorean tree; any correspondence from those levels to individual three-dimensional solids requires additional geometric data.

The same child-at-infinity test on $\mathbf P^1(\mathbb Z/p^s)$ gives full covariance exactly when $p^s\mid2^e-1$; the positive $C$ branch still reaches zero and hence infinity. At $e=32$ the product of the five primes is squarefree, so every one of these five prime-level child-set returns fails on its first square lift.

### Two signed Collatz clocks distinguish 19 and 61, with a common count of 56

**PROVED.** On $\mathbb F_p$ for an odd prime, let $F_c(x)=3x+c$ for either $c\in\{-1,1\}$. The change of coordinate $y=2x+c$ sends each signed affine map to $M(y)=3y$. Compare it in this coordinate with $D(y)=2y$. The following two finite return tests each select a unique prime.

| Equality of maps on the entire field | Unique prime | Action on nonzero coordinates |
|---|---:|---|
| $M^3=D^3$ | 19 | $D$ and $M=D^{13}$ are each one 18-cycle; their common cube has three 6-cycles |
| $M=D^6$ | 61 | $D$ is one 60-cycle; $M$ has six 10-cycles |

The equalities are exactly divisibility of $3^3-2^3=19$ and $2^6-3=61$, respectively. At 19, $2^9=-1$, $2^3=8\ne-1$, and $2^{13}=3$. Moreover $\gcd(2^9+1,3^9+1)=19$, so the *simultaneous* ninth-step sign change also singles out precisely this prime. At 61, $2^{30}=-1$, $2^{20},2^{12}\ne1$, and $3^5=-1$. These checks give the stated orders. This comparison concerns the unhalved affine branches on a finite field. In the negative signed integer branch the distinguished input 19 gives $3\cdot19-1=56$, and the accelerated odd output after three halvings is 7. [Inherited cubic difference](../natural_number_roles_20261004.md)

At the selected projective level 61 the [folded ternary tree](BERGGREN-GAME.md) has 62 addresses; exactly $0,\infty,\pm1,\pm i$ have a repeated child. The remaining **56** have three distinct children. Level 59 gives the same count with only four collisions; it fails $M=D^6$, so the clock distinguishes the two. The native Snaky **19** counts inequivalent six-stone forks under translations and square symmetries. This finite-field construction does not furnish an action on those nineteen planar types. [Native Snaky fork count](../snaky19_prime_late_area_20261207/SNAKY.md)

There is a uniqueness test for the common value 56. Replace 2 by $b\ge2$ and 3 by $a=b+1$, keeping both comparison horizons. Set $P=a^3-b^3$ and $Q=b^6-a$. Compare the signed step $aP-1$ with the six-collision count $Q+1-6$ (the latter is a tree count when $Q>5$ is a prime splitting $-1$). The difference factors as
$$
  (Q-5)-(aP-1)=(b-2)(b^5+2b^4+4b^3+5b^2+4b+3).
$$
Equality is possible only at $b=2$, even before imposing either primality condition. The cube, sixth iterate, and six excluded parents are explicit inputs to this statement.

For the unrestricted clock length $e$, first returns mean primes having $\operatorname{ord}_p(2)=e$. Among the indicated lengths they are

| $e$ | 1 | 2 | 3 | 5 | 6 | 12 | 18 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First-return primes | none | 3 | 7 | 31 | none | 13 | 19 | 37, 109 |

These follow by factoring $2^e-1$ and excluding prime factors already present at proper divisors of $e$. Thus 19 first appears at 18 and its double-minus-one, 37, first appears at 36 together with 109. Prime 61 first appears at length 60. [Arithmetic and physical child-set replay](check_berggren.py)

### The unique Moore stage and the two Kuratowski axes

**PROVED.** At each dyadic stage take the actual two-site supports of $S_j$: unordered pairs of returning primes. Join two supports when disjoint. The resulting infinite family $KG(S_j,2)$ contains exactly one Moore graph of diameter two. It is the Petersen graph and it occurs exactly at clock length 32. Before then there are at most four labels, giving an empty, edgeless, or disconnected matching graph. On five labels there are ten vertices; each pair has three disjoint neighbors, and two distinct intersecting pairs have the unique common neighbor complementary to their three-element union. Thus there are no triangles or squares, every distance is at most two, and each radius-two ball has the Moore count $1+3+6=10$. With at least six labels three disjoint pairs already give a triangle, incompatible with the diameter-two Moore bound. Each later Fermat number supplies at least one new prime, since the Fermat numbers are pairwise coprime. This gives a unique stage by a graph predicate, independently of specifying the stopping clock in advance.

At this stage the same supports are the ten edges of $K_5$. The birth order gives a cyclic order on the five labels by joining the last back to the first. The five consecutive pairs and five nonconsecutive pairs give two Petersen pentagons; each vertex has just one neighbor on the other pentagon. Contracting this matching gives $K_5$. For the other axis delete the birth-distinguished vertex $\{3,5\}$. Write $U=\{17,257,65537\}$. The six pairs $\{3,p\},\{5,p\}$ for $p\in U$ give the two shores, the three degree-two vertices $U\setminus\{p\}$ subdivide the matching cross-edges, and suppressing them gives $K_{3,3}$. The [inherited support theorem](../prime_cycle_surfaces_20261207/SUPPORTS.md) identifies what the figurate counts forget: restricting multisets to at most two distinct labels gives the polygonal axis, while increasing the allowed support gives the simplex axis.

### From five prime labels to five inscribed cubes and all five Platonic types

**PROVED.** Use the Petersen graph obtained above. Exactly two of its twelve labeled-pentagon six-face choices form a hemi-dodecahedral surface, and those two choices partition the pentagons. The consecutive-pair pentagon from the arithmetic birth order therefore chooses one face system unambiguously. If the birth order is discarded, the two alternatives remain. The spherical double cover of this projective-plane map is a dodecahedral map; use its regular Euclidean realization. Its ten antipodal vertex axes are the ten two-prime supports. [Pentagon choice and spherical cover](../prime_cycle_surfaces_20261207/SUPPORTS.md#which-six-of-the-twelve-petersen-pentagons-form-a-surface) · [THM-4839, hemi-dodecahedral Petersen map](../../../01-canon/theorems/THM-4839-unit-cayley-graphs-toroidal-maps-petersen-klein-four-belyi-pythagorean-frey.md)

For each prime $p$ take the four pairs containing $p$. They form a maximum independent set of Petersen. These are all its independent four-sets: a pairwise-intersecting family of edges of $K_5$ lies in a star unless it is contained in a triangle. The four axes of each such star lift to the eight vertices of a **regular cube** inside the dodecahedron. Each dodecahedral vertex occurs in exactly two cubes, namely the two named by its prime pair, and two different cubes share exactly one antipodal axis.

For a metric proof write $\phi=(1+\sqrt5)/2$. The twenty dodecahedral vertices have squared norm three and can be taken as $(\pm1,\pm1,\pm1)$ together with cyclic coordinate permutations of $(0,\pm\phi^{-1},\pm\phi)$. On two different axes the absolute dot product is $\sqrt5$ for neighbors in folded Petersen and 1 otherwise. This follows by direct multiplication; the positive $\sqrt5$ pairs are exactly the thirty shortest edges before folding. Four independent axes therefore have representatives of squared norm three and mutual dot products $\pm1$. Orient three of them to have dot product $-1$ with the first. In their $4\times4$ Gram matrix, according as the other three signs contain $0,1,2,3$ positive entries the determinant is $0,32,32,48$. Four vectors in three dimensions force the zero determinant, so all four oriented representatives are the vertices of one regular tetrahedron. They are congruent to the four alternating vertices of $(\pm1,\pm1,\pm1)$, and adjoining their negatives gives the regular cube. Conversely any cube inscribed on these vertices shares the dodecahedron's circumsphere and hence its center; its four axes must be independent. Thus the five stars exhaust the inscribed cubes. [Exact golden-ratio incidence check](check_berggren.py)

The dodecahedron and its dual give two types. The five prime-labelled cubes and their dual octahedra give two more. The two alternating tetrahedra of each cube give the fifth type. They give ten distinct tetrahedra because two different cubes share only two vertices. This is a construction of **all five three-dimensional Platonic types from the unique Moore stage**. The natural per-prime objects are the five cubes; duality and tetrahedral vertex selection produce the different types. No choice of bounded additive representations in the Pollock conjectures follows from these incidences. [Independent figurate representation results](SIMPLEX-DYADIC.md)

One explicit prime-to-type bijection uses the extra convention of increasing vertex count. Birth order then assigns $3,5,17,257,65537$ to the tetrahedron (4), octahedron (6), cube (8), icosahedron (12), and dodecahedron (20), respectively. Increasing face count instead gives their respective duals. The incidence construction provides precisely this test of which part of an assignment depends on a convention.

### Which projective symmetries actually preserve the ternary siblings?

**PROVED.** On $\mathbf P^1(\mathbb F_p)$ at every odd prime, the full group of **projective** permutations preserving every folded, unlabelled child set is
$$
                       \{1,J\},\qquad J(x)=(x+1)/(x-1).
$$
For $p\ge7$, conjugating one branch by an automorphism gives a Möbius map whose value at every address agrees with one of $A,B,C$. Two distinct Möbius maps agree at at most two projective points. Three such agreement sets would cover at most six points, so the conjugate must identically equal one of the three. The distinct branch maps are consequently permuted. The branch $B$ has two distinct geometric fixed points (its fixed-point discriminant is 8); $A,C$ each have a repeated fixed point, respectively $1,\infty$. Therefore $B$ is fixed under conjugation, and $A,C$ are fixed or exchanged. If both are fixed, commutation with $C(x)=x+2$ makes the projective map a translation, and preserving the fixed point 1 of $A$ makes that translation the identity. The inherited [leg-swap involution](BERGGREN-GAME.md#two-all-depth-protected-pairs) exchanges $A,C$ and commutes with $B$, accounting for the other case. For $p=3,5$, checking the 24 and 120 projective maps, respectively, gives the same two. The argument with more than six addresses also applies unchanged to finite extension fields of odd characteristic and size at least seven.

Thus none of the five Platonic rotation groups acts faithfully *by projective transformations preserving this sibling relation*. The clock at the selected levels returns by the identity. The obstruction concerns a specified action on the modular projective address labels; it does not constrain other geometric data one might attach to them.

There is even a base-field obstruction after forgetting the sibling relation. Among $p=3,5,17,257,65537$, only $p=5$ has an element of order five in $\mathrm{PGL}_2(\mathbb F_p)$, since its order is $p(p^2-1)$ and the other four primes are $\pm2\pmod5$. Both the dodecahedron and the icosahedron have rotations of order five. Consequently assigning their respective rotation groups to *distinct* base primes is impossible even in the unrestricted projective groups.

**Minimal ambient extension.** The common rotation group $A_5$ of those two dual solids does embed in $\mathrm{PGL}_2(\mathbb F_{p^2})$ for each of the other four selected primes. Here is an explicit construction. Set $q=p^2$ and take $\zeta$ of order five in $\mathbb F_{q^2}$. Since $q=-1\pmod5$, the trace $t=\zeta+\zeta^{-1}$ belongs to $\mathbb F_q$. This field contains $i$ with $i^2=-1$. For $R=t^2-3$ choose $X=(1+R)/2$, $Y=(1-R)/(2i)$, so $X^2+Y^2=R$. Set $a=(X+1)/2$, $b=(Y-t)/2$, and take
$$
      S=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
      T=\begin{pmatrix}a&b\\b+t&1-a\end{pmatrix}.
$$
Both have determinant 1. The traces of $S,T,ST$ are respectively $0,1,t$. They have projective orders $2,3,5$: $S^2=T^3=-I$, and $ST$ has eigenvalues $\zeta,\zeta^{-1}$. A scalar $T$ is excluded by the order of $ST$. Thus these matrices give a nontrivial image of the simple rotation triangle group $\langle s,t\mid s^2=t^3=(st)^5=1\rangle\simeq A_5$, and hence a faithful copy. The standard presentation follows from the 120 flag triangles in the spherical icosahedral tessellation: adjacent flag reflections have the three vertex relations and the even subgroup has 60 elements. The permutations $(12)(34)$ and $(135)$ satisfy the rotation relations and generate $A_5$ (their subgroup has order divisible by 30, and $A_5$ has no index-two subgroup). At $p=5$ already in the base field the same $S$ and $T=\bigl(\begin{smallmatrix}1&1\\-1&0\end{smallmatrix}\bigr)$ have projective orders $2,3,5$ for $S,T,ST$, the last a nontrivial unipotent. Quadratic extension is thus exactly the minimal field degree for those four missing ambient actions. The two dual polyhedra still have the same rotation group, and the native sibling-preserving subgroup remains of order two.

### Which ordered phase registers close at all prime powers?

**PROVED.** Let $p$ be odd. Write $\boxplus_p$ for digitwise addition in base $p$ with no carries. Let $H$ be any compatible bijection of $\mathbb Z_p$, and $K(g)=\kappa g+b$ with $\kappa$ a $p$-adic unit and $b\in\mathbb Z_p$. In the ordered-register dynamics
$$
                  (h,g)\longmapsto(h+1,K(g)\boxplus_p H(h+1)),
$$
every state modulo every $p^s$ has least period $p^s$ **if and only if** $\kappa\equiv1\pmod p$. At a successful prime the inverse-limit dynamics is conjugate to $(h+1,u)$ on $\mathbb Z_p^2$, by labeling the register at clock phase zero as in the [binary register theorem](BERGGREN-GAME.md#a-reversible-two-register-system-and-its-ordered-pair-decomposition).

Modulo $p$ one full clock cycle has linear coefficient $\kappa^p=\kappa$. Returning *all* register values requires $\kappa=1$ in $\mathbb F_p$. In that case the first-level composite has shift $pb+\sum_{j\bmod p}H(j)=0$ because the residues of an odd prime sum to zero.

For lifting, let $m=p^s$, work modulo $pm$, and let $\tau$ add $m$ in the last digit. The register maps $F_j(g)=K(g)\boxplus_p H(j)$ commute with $\tau$ since $K(g+m)=K(g)+m\pmod{pm}$. Write $H(j+rm)=H(j)+m\delta_{j,r}$ at this level. For fixed $j$, the $p$ digits $\delta_{j,r}$ permute $\mathbb F_p$, so their sum is zero. If $W=F_m\cdots F_1$, the $r$th clock block has composite $\tau^{\sum_j\delta_{j,r}}W$. Combining the $p$ blocks cancels all these extra powers. By induction $W$ fixes each lower residue and commutes with $\tau$; on each $p$-element fiber it is a translation. Thus $W^p$ is the identity. The first register forces the exact period. The same proof of sufficiency works for any compatible nonlinear $K$ acting by translations on the last digit of every fiber, including a translation modulo $p$. At the prime two every compatible bijection automatically acts by a translation on each two-element fiber, and its exceptional first-level period is four.

For $\kappa=2^e$ and odd $p$, the return criteria at prime level of the Berggren tree and at **all** prime-power levels of the ordered register are exactly the same. The geometric observation lifts differently: a surviving register clock still cycles at each $p^s$, while the projective child labels require the stronger equality $\kappa=1\pmod{p^s}$. This is an explicit interface between a native ternary address tree and an ordered-pair clock with digitwise addition. [Exact branch, factor and register checks](check_berggren.py)
