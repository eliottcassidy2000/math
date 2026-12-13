# The unique return of odd pole descent to the ternary Moore tower

**PROVED.** Take the odd Moore cycles $C_3,C_9,C_{27},\ldots$ with their reduction maps. At each depth use the same directed triangle on the three digit labels in every fiber, and compare two addresses by their first differing ternary digit, in the cyclic group coordinate (least significant digit first). The least elliptic pole orders of these tournaments start
$$
                     3,\ 7,\ 19,\ 55,\ 163,\ldots .
$$
There is exactly **one pair of distinct levels** for which iterating the prime Paley pole operation takes the upper pole order to the lower. It is $19\to11\to7$. The next Paley pole is 5. The fixed pole at the root is 3. Together these give exactly the polygon sizes $3,5,7,11,19$. The proof selects the exceptional levels across the infinite tower before testing any primes or consulting any solids.

### Why the return is unique

On a fixed smooth real Weierstrass curve, the least pole order at the origin of an odd function inducing a given cyclic sign rule is $2a+1$, where $a$ is the number of directed triangles through the first-step arc. On $3^{j+1}$ ternary addresses that arc goes from the first residue block to the second. Its triangle can close at any of the $3^j$ vertices of the third block and nowhere else. The order is therefore $U_j=1+2\cdot3^j$. Changing the common sign at any ternary level has no effect. These are the lexicographic tournaments on the fibers. Comparing directly around each long Moore circle instead gives $a=1$ and constant pole 3. [Marked pole law and the two comparisons](ELLIPTIC-MOORE-COVERS.md)

There is a symmetry characterization of the ternary comparison. On $3^d$ vertices maximize the power of three dividing the order of the tournament automorphism group. Independent cyclic rotations of the children at each of the $(3^d-1)/2$ internal nodes form a group $W$ of order $3^{(3^d-1)/2}$. This attains the entire three-part of $(3^d)!$, by the factorial valuation formula. Consequently any maximizer contains a conjugate of $W$, by the Sylow conjugacy theorem. On ordered pairs of distinct leaves the $W$-orbits are classified by the first differing level and the sign of the digit difference there: ancestors move the common prefix and descendants in the two separate branches move the suffixes independently. A $W$-invariant tournament must choose a sign at each level. Conversely each of those choices works, and independent changes of digit coordinate $t\mapsto-t$ identify their abstract tournaments. Thus the orientation above is unique up to isomorphism under this extremal symmetry rule. Any cyclic generator acting transitively on its leaves crosses the top three blocks, so its pole still has the displayed value.

At a prime $p\equiv3\pmod4$, the quadratic-residue tournament has $a=(p+1)/4$ on every arc. It too has a symmetry characterization in the marked field coordinate. A subgroup of multipliers preserving all arcs cannot contain $-1$. The largest possible multiplier group has index two and is the square subgroup of $\mathbb F_p^*$. Its two orbits on nonzero differences force precisely the Paley sign or its converse. At $p=5$ the index-two subgroup contains $-1$, so this selection fails. More generally merely requiring a constant arc count in a regular tournament forces $(p+1)/4$ by averaging. Its least pole is $L(p)=(p+3)/2$. Extend this affine expression temporarily to real numbers. Since $L(x)-3=(x-3)/2$, a return from level $j$ to a different level $i$ after $h\ge1$ steps requires
$$
               3^j-1=2^h(3^i-1),\qquad j>i\ge1.
$$
The root $U_0=3$ is a fixed point and cannot be reached in finitely many affine steps from a larger input. In fact the displayed equation has only $(j,i,h)=(2,1,2)$.

For the proof, $3^i-1$ divides $3^j-1$ only when $i\mid j$ (reduce $j$ modulo $i$). Put $m=j/i$, $x=3^i$. The geometric sum $(x^m-1)/(x-1)$ must be a power of two. An odd factor of $m$ greater than one would give an odd divisor greater than one of the sum. If $4\mid m$, then $x^2+1$ divides the sum, although $x^2+1>2$ is twice an odd integer. Hence $m=2$. Now $3^i+1$ is a power of two. For even $i$ it is $2\pmod8$ and greater than two. For odd $i$ it is $4\pmod8$ and must equal four. This forces $i=1$ and proves the assertion. It also rules out two different positive levels reaching a common later value under different numbers of affine steps, except when one lies on this same return.

The arithmetic candidates really support the tournaments required by the construction: $19,11,7$ are primes congruent to three modulo four. At five the quadratic character is even under negation, which ends Paley descent. The root three supports both the circle and Paley comparison. A literal extra step $5\to3$ is available using the circle sign $y$; it uses a different comparison. There is no need to append that step to obtain the five sizes.

The factor argument generalizes independently of the tournament interpretation. For any odd integer $b\ge3$, two distinct positive powers $b^i-1,b^j-1$ have the same odd part exactly when $i=1,j=2$ and $b+1$ is a power of two (with $i<j$). After the argument giving $m=2$, even $i$ is excluded as above. For odd $i>1$, $(b^i+1)/(b+1)$ is odd and greater than one. The ternary case is the first base, and the three-cycle is the unique nontrivial regular tournament with exactly one directed triangle through every arc, by the average $(n+1)/4$.

### The whole inverse basin, including composite tournament orders

The prime rule above is a special case of a multivalued relation. On any odd cyclic group permit **every** translation-invariant tournament whose arc-triangle counts form an ultrametric. Draw an arrow from its order to its least marked elliptic pole order. The [classification](TRIANGLE-METRICS.md) gives all possibilities: a top Paley quotient of prime order $r\equiv3\pmod4$ above blocks of size $h$, with all prime factors of $h$ also three modulo four, gives
$$
                      rh\longrightarrow b=1+h(r+1)/2.
$$
Conversely each such choice occurs. The arbitrary orientations of the deeper allowed levels do not change this arrow. This relation is defined on the cyclic hierarchy class; with all odd sign functions allowed, *every* odd pole from 3 through the group order can occur.

**PROVED.** The complete inverse basin of the least terminal odd prime, 5, consists of exactly seven orders. Its prime members are $5,7,11,19$. Together with the fixed ternary root these are the five polygon sizes even after admitting every composite cyclic hierarchy as an intermediate.

| Target $b$ | All source orders | Top quotient and child size $(r,h)$ |
|---:|---|---|
| 5 | 7 | $(7,1)$ |
| 7 | 9, 11 | $(3,3),(11,1)$ |
| 11 | 19 | $(19,1)$ |
| 19 | 27, 33 | $(3,9),(11,3)$ |
| 9, 27, 33 | none | |
| 3 (separate fixed component) | 3 | $(3,1)$ |

For completeness, any possible child size must be an odd divisor of $(b-1)/2$, and then $r=2(b-1)/h-1$ is forced. Discard primes of $h$ that are one modulo four and require $r$ to be prime and three modulo four. This gives exactly the table, with no bound on candidate starting orders. In particular 19 has two composite parents despite its failure to have a prime parent. The pure ternary cover orders 9 and 27 occur as genuine leaves. The competing terminal prime 13 has the longer incoming prime path $163\to83\to43\to23\to13$. Thus selecting the least terminal or requiring a return between pure ternary levels makes a real difference.

### A second all-depth selection on one elliptic curve

Let $E$ be a smooth split real elliptic curve in short Weierstrass form. The identity component is a circle. Write $B=E[2]\setminus\{O\}$ for its three geometric nonidentity points of order two, all real in the split case. Every odd rational function regular away from $O$ has the form $y h(x)$ and vanishes at **all three** points of $B$. Each additional nonbranch zero comes with its inverse. This accounts for the additive three in the pole law by a zero divisor. The choice of split model makes that divisor fully visible over the reals.

For $k\ge1$ require the odd function to vanish on the identity-component points of *exact* order $2^{k+1}$. There are $2^k$ such points. The least one-pole order imposing this vanishing is exactly
$$
                 V_k=3+2^k.
$$
Each of the $2^{k-1}$ additional inverse pairs needs a distinct root of $h$. The product of their linear abscissa factors attains the bound, and the minimizing function is unique up to a scalar. With no extra zeros the minimum is $V_0=3$ (this is the empty-shell convention). The shell maps two-to-one to the preceding shell by ordinary elliptic doubling for $k\ge2$. Keep $B$ fixed and double the other zeros. This gives actual maps between these marked zero sets, with three singleton fibers, of sizes $V_k\to V_{k-1}$. At the bottom the two points of exact order four double to the same member of $B$, giving a three-element fiber in $5\to3$.

Now ask when the least pole for a ternary-address orientation and the least pole for a primitive dyadic zero shell on the **same** curve are equal. Apart from the base 3 this requires $3^j-1=2^{k-1}$. If $j$ is odd, $(3^j-1)/2$ is odd and can be one only at $j=1$. If $j=2t$, then $3^{2t}-1=(3^t-1)(3^t+1)$, so the two factors differing by two must be the consecutive even powers of two $2,4$. Hence $j=2$. The complete list is

| Ternary addresses | Ternary pole | Dyadic condition of the same minimum degree | Paley pole of that size |
|---:|---:|---|---:|
| 3 | 3 | only the three forced branch zeros | 3 |
| 9 | 7 | exact order 8 on the identity circle | 5 |
| 27 | 19 | exact order 32 on the identity circle | 11 |

The two columns of pole orders thus give all five sizes without asking for a particular initial run of primes. At the 27-address match there are eight positive-sheet zero gaps and $27-8=19$. More generally $3^{j+1}-(3^j-1)=U_j$. Here the two terms are $3^3$ and $2^3$, giving the inherited simultaneous third-step return $3^3\equiv2^3\pmod{19}$ of the signed linear clocks. [Collatz and Berggren return at 19](FERMAT-CLOCK.md#two-signed-collatz-clocks-distinguish-19-and-61)

**Equal degree and simultaneous realization have different answers.** In the positive half of the real group circle use the normalized coordinate $0<t<1/2$. The primitive dyadic roots are at the odd multiples of $2^{-k-1}$. At $N=9,k=2$, the two roots at $1/8,3/8$ give, up to a common sign, the pattern $+,-,-,+$ on steps 1 through 4; this is a ternary orientation. At $N=27,k=4$, steps $1/27$ and $2/27$ both lie between $1/32$ and $3/32$, giving equal signs. The two steps have opposite first ternary digits, so every admissible ternary orientation assigns them opposite signs. Thus at the top match the two minimizing functions always differ.

One can even measure the discrepancy. If an odd function of pole 19 realizes one of the ternary patterns, all eight positive roots must occupy its eight open sign-change gaps, one per gap in sorted order. The infimum of the largest circular displacement required from the eight dyadic positive roots to those gaps, optimized over the ternary sign choices, is $5/288$ of one turn. It is not attained since a root at a sampled point produces a tie. The [exact checker](pole_return.py) evaluates the eight sign choices using rational endpoints, independently of the curve's real parametrization by abscissae.

### Three shared points in a finite-field fold

Take $E_p:y^2=x^3-x$ for an odd prime $p\equiv3\pmod4$. The abscissae $X_p$ of its affine rational points and the abscissae of its negative twist cover $\mathbb F_p$ and meet exactly at $-1,0,1$. Indeed $x^3-x$ is odd and exactly one of a nonzero value and its negative is square. Negating $x$ interchanges the two abscissa sets. Consequently $2|X_p|-3=p$, or $|X_p|=L(p)$. Equivalently, affine elliptic inversion has three fixed points among $p$ affine points, giving $(p+3)/2$ orbits. At $p=3$ every affine point is one of the three fixed points. The standard point-count argument appears in [Rolen's elliptic-curve notes](https://math.vanderbilt.edu/rolenl/ModularFormsLecture8.pdf).

This is a literal three-branched affine fold at each input prime. Starting again over the field of the new order is a change of characteristic. For instance the 11 abscissae inside $\mathbb F_{19}$ have induced Paley outdegrees $4,4,4,4,5,5,5,6,6,6,6$; the Paley tournament over $\mathbb F_{11}$ is regular. The [arc-disagreement subset and its Legendre trace](ELLIPTIC-POLE-DESCENT.md) give another geometric fold and a quantitative obstruction to inheriting regularity.

### What selects the polygons, and what extra data identify the solids?

The ternary sides of this construction are the fibers of $C_{3^{j+1}}\to C_{3^j}$ and their directed three-way comparisons. The degree-two Moore cycles themselves have an infinite path as their universal graph cover. The [signed Berggren address dictionary](../nested_bucket_ternary_moore_cover_berggren_20261208.md) supplies a compatible word alphabet. Its underlying abstract tree alone supplies no odd elliptic pole order or primality test.

The concurrent [Petersen transport and dyadic fringe](../../../research/ramanujan_odd_pole_dyadic_fringe_petersen_ternary_transport_20261213.md) independently gives $3+2^k$ from three fixed ports and the free descendants of one directed edge of a trivalent tree. The primitive dyadic vanishing problem above explains why a single elliptic function has to count both registers. The fifteen Petersen edges themselves admit a geometric realization as the nonzero 2-torsion in five four-branch-point Jacobians. A physical lap of the pentagon exchanges two of the three ports and fixes the third. On refined cyclic kernel choices even a repaired three-cycle splits into at least two orbits from modulus eight onward. [Elliptic interpretation and sharp transport theorem](PETERSEN-ELLIPTIC-PORTS.md)

The independent [regular spherical refinement](PLATONIC-POLE-FLAGS.md) produces primal and dual polygon sizes $2+3^j$ and $1+2\cdot3^j$ at the spherical stages $j=0,1,2$. Their relation is exactly the pole fold above. The resulting order pairs are $(3,3),(5,7),(11,19)$ for tetrahedron/self-dual, octahedron/cube, and icosahedron/dodecahedron. The [three flag reflections and their positive Gram test](MOORE-POLE-TREE.md) give another intrinsic selection of the five spherical types. Once these polygon sizes are known, their peaks $\max(1,p-3)=1,2,4,8,16$ give the five norm-circle orders $2^d+1=3,5,17,257,65537$ in the [previous Berggren–Fermat selector](FERMAT-CLOCK.md). This finite identification makes no claim that there are only five Fermat primes.

As a quick independent check, ascend the inverse numerical pole rule $x\mapsto2x-3$ from the least odd terminal prime 5. Its first four values are $5,7,11,19$, followed by $35=5\cdot7$. On the primitive-triple ray, 35 has two primitive realizations with that odd leg, $(35,612,613)$ and $(35,12,37)$; the prime legs had one. Indeed coprime factors of $n^2=(c-b)(c+b)$ split the prime-power factors of $n$ into two complementary sets. The later value 67 on the same dyadic ray is prime, and the later ternary pole 163 is prime. The proof of the return therefore needs the all-depth argument, not an assumed last prime.

**Predictions and incoming work.** Before updating from `adb47a642d` to `78f5e2de79`, the predictions were a fixed 3, a first terminal circle at 5, failure at 35 and a doubling law for the excess over three. These held. The expectation that 19 might require an initial-segment convention was too weak: the unique return and the dyadic zero-shell intersection both identify it among *all* ternary levels. The incoming minimum-Schütte tournament work used marked neighborhoods and excluded an induced triangle module in its own extremal problem. Here the induced abscissa neighborhood likewise needs its degrees retained when a new field is substituted; the proofs and extremal objects are different.

**Reproduction.** Run `python3 -B pole_return.py` in this directory for exact pole counts, zero-shell positions and finite-field folds. The infinite-level conclusions follow from the factorization proofs.
