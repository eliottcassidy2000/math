# The cubic critical value on two inverse Collatz sections

Write $C(a,b)=4a^3+27b$. Throughout the first construction $b$ is a free parameter. For $p(X)=X^3+aX^2+b$ one has
$$
 27p(-2a/3)=C(a,b),\qquad \operatorname{disc}(p)=-bC(a,b).
$$
These identities are over characteristic zero, or in the displayed form away from 2 and 3. The critical points are $0,-2a/3$. For $a\ne0$, set $Y=1+3X/a$. The equation $p(X)=0$ becomes $D_3(Y)=T$ with
$$
 D_3(Y)=Y^3-3Y,\qquad T=-2-27b/a^3,\qquad R=C(a,b)/a^3=2-T .
$$
For $T=t+t^{-1}$, the operation $T\mapsto D_3(T)$ raises $t$ to its cube, and the induced operation on the critical value is
$$
               R\longmapsto R(3-R)^2,\qquad R=-(t-1)^2/t .
$$
It follows simply by expanding $2-D_3(T)=(2-T)(T+1)^2$. The trace records a point of the multiplicative circle up to inversion, with the two fixed endpoints $t=\pm1$.

## A common marked cubic for the actual denominator-nine and denominator-27 boards

**PROVED.** At every width $h$, let $X_j(y)=G_j^{-1}(Q_h^{-1}(y))$ be the actual raw heap under an output word $y$, where $G_2(x)=(x-2)/9$ and $G_3(x)=(x-14)/27$. The congruence
$$
 X_3(y)=3X_2(y)+8,\qquad X_3(y)+4=3(X_2(y)+4)\pmod {2^h}
$$
holds for every word. With $t_j=\exp(2\pi i(X_j+4)/2^h)$, the *same output heap* has $t_3=t_2^3$, $T_3=D_3(T_2)$ and $R_3=R_2(3-R_2)^2$. Equivalently $a=1$, $b_j=-(T_j+2)/27$ gives the literal coordinate $R_j=4+27b_j$. Cubing permutes these dyadic roots of unity. Recovering a raw address from its trace requires only the sign in $t$ versus $t^{-1}$, or $x$ versus $-8-x$. This construction uses inverse addresses, where the simple conjugacy is exact. [Definitions and unrestricted counts](RATIONAL-SECTION.md)

**Exact tensor on the remaining signs.** Choose any *ordered* four folded labels $m_i\in[0,2^{h-1}]$ for $|X_2+4|$ on the cyclic residue interval. At each nonendpoint use two possible raw lifts $x_i^{\pm}=\pm m_i-4$; at an endpoint use just one. There are $k\le4$ sign variables $u_i$. Each of the three four-heap XORs is affine over $\mathbb F_2$ in $u$:
$$
                  Y(u)=y_0+Yu,\quad B(u)=b_0+Bu,\quad D(u)=d_0+Du .
$$
Here the three vertex arrays are respectively $Q_h((x_i-2)/9)$, $x_i$ and $3x_i+8$; each constant is the XOR at the positive lifts, and each column is the XOR of the two values at that coordinate's lifts. All three lower-case constants are binary words. For this ordered fiber the signed difference of the successful counts, denominator nine minus 27, is exactly
$$
 n(Y,B;y_0,b_0)-n(Y,D;y_0,d_0),\quad
 n(A,B;c,d)=
 \begin{cases}
 2^{k-\operatorname{rank}[A;B]},&(c,d)\in\operatorname{im}[A;B],\\
 0,&\text{otherwise}.
 \end{cases}
$$
Indeed one solves the raw XOR system simultaneously with the output plane system. Summing these signed integers over ordered folded labels and dividing by $4^h$ recovers the unrestricted energy difference, including degeneracies. To impose interlacing one must also test the bit supports of the selected four addresses on each side. The formula makes no assumption that the signs are independent conditional on a passing output plane.

**FINITE-EXACT obstruction inside the interlaced contribution.** Already at width five, the *same entire multiset* of folded labels $\{0,5,8,13\}$ gives opposite comparisons on two genuine losing output planes.

| Output heaps | Raw $X_2$ in output order | Raw $X_3$ in output order | $X_2$ XOR | $X_3$ XOR |
|---|---|---|---:|---:|
| 2,9,17,26 | 28,23,15,4 | 28,13,21,20 | 0 | 16 |
| 2,15,23,26 | 28,9,1,4 | 28,3,11,20 | 16 | 0 |

Both output planes and the winning raw plane in each row interlace across every bit cut. For a zero-XOR quartet use its three directions from the first vertex. A cut exists exactly if some nonzero direction has its highest set bit strictly below the lowest set bit of another. The degree-three trace update gives the same new four traces for both rows, so even all later traces cannot distinguish them. The rank formula retains the precise information which the critical readings discard. This obstruction concerns the comparison on individual planes. The sign of the unrestricted sum at all widths remains open. [Finite replay](cubic_clock_reads.py)

## A valuation computable from the intrinsic three pairings

**PROVED.** For four distinct ordinary representatives $x_1,\ldots,x_4$, let $r_1=x_1x_2+x_3x_4$, $r_2=x_1x_3+x_2x_4$, $r_3=x_1x_4+x_2x_3$. Write $S,P,Q$ for their elementary symmetric functions and put $I=S^2-3P$, $J=2S^3-9SP+27Q$. Then
$$
 C(-3I,J^2)=-729\prod_{i<j}(x_i-x_j)^2 .
$$
Indeed $4I^3-J^2=27\prod_{i<j\le3}(r_i-r_j)^2$ by the cubic discriminant identity. Each difference of pair readings is a product of two differences of original heaps, using the six pairs exactly once. This specialization of $C$ has dyadic valuation $2\sum_{i<j}v_2(x_i-x_j)$. An arbitrary dyadic tree isometry preserves it on all four distinct addresses, whether they still XOR to zero or not. This explains the failure of a valuation-only selector directly on the three pairings of the tensor. [Three-pairing transfer](RATIONAL-DOMINANCE-TENSOR.md)

## Which signed Collatz, Snaky and Fermat clocks resolve the two powers?

The two balanced inverse Collatz words have the same multiplier $\lambda=4/3$. At 19 it is also the exact scalar of the staircase Snaky walk and the marked fraction-machine step. At an odd prime $p\ne3$ let $t$ be either $\lambda$ or $-\lambda$. Comparing $t^9+t^{-9}$ with $t^{27}+t^{-27}$ is equivalent to testing $t^{36}=1$: equality of two traces means that the two nonzero roots are equal or inverse, and $18\mid36$. The unquotiented powers themselves agree exactly when $t^{18}=1$. In particular:

| Prime | Order of $4/3$ | Trace of $\lambda^9$ | Trace of $\lambda^{27}$ |
|---:|---:|---:|---:|
| 19 | 18 | 17 | 17 |
| 37 | 3 | 2 | 2 |
| 61 | 15 | 17 | 43 |

Thus the 61-read distinguishes two powers that the 19/37 pair cannot separate. These are measurements of the multiplicative clock. The preceding dyadic construction specifies how cubing acts on the actual two heap addresses. [Snaky transfer and its three reader primes](SNAKY-CLOCK.md) · [Fraction machine with 19, 37 and 61](FRACTION-CLOCK-19.md)

There is an exact selection within the Snaky reader set. On the signed clock $t=-4/3$ the first index $j$ with $R(t^{3^j})=0\bmod p$ is respectively **0, 2, 3** for the three allowed primes **7, 19, 109**. This is equivalent to $p\mid4^{3^j}+3^{3^j}$. At $j=0,1,2$ these numerators are $7$, $7\cdot13$ and $7\cdot13\cdot19\cdot163$. At $j=3$ the factorization is $7\cdot13\cdot19\cdot109\cdot163\cdot3727\cdot157411$. All three marked primes divide their first numerator exactly once. Multiplying the exponent by three afterwards leaves that valuation unchanged, by factoring $u^3+v^3$ when $u+v\equiv0\bmod p$. Consequently the critical value has valuation **exactly two** from that first tick onward. The other prime factors show that this test alone does not characterize Snaky's readers. At 19 the doubled valuation of this scalar coexists with the proved failure of a primitive walk reading to lift modulo $19^2$.

At every Fermat prime $p=2^{2^j}+1$, $j\ge1$, $4/3$ has order $p-1$. Indeed $p\equiv5\pmod{12}$ gives $(3/p)=-1$ and the group order is a power of two. The two marked traces therefore match exactly for $p=5$ in this family. There is a second, distinct use of the Fermat prime on the packet's norm circle: on the actual circle of order $p$ in a binary quadratic extension, cubing induces $T\mapsto T^3+T$. At $p>3$ the ninth and 27th powers give different traces for *every* nonidentity circle label because its order $p$ does not divide 36. In this characteristic the literal scalar $4a^3+27b$ reduces to $b$; the retained trace carries the extra data. [Fermat circle and losing five-sets](PETERSEN-CIRCLES.md)

## A free-parameter elliptic family and the Pollock cube

**PROVED in characteristic zero.** The same literal expression with independent $a,b$ controls the two ends of a 3-isogeny. Assume $bC(a,b)\ne0$. On
$$
 E:\quad y^2=x^3+(ax-b)^2
$$
the point $(0,b)$ has order three since its tangent $y=b-ax$ has triple contact. A quotient model is
$$
 E':\quad Y^2=X^3+a^2X^2+18abX+16a^3b-27b^2 .
$$
The map is $X=x-4ab/x+4b^2/x^2$, $Y=(dX/dx)y$. Substitution gives the equation of $E'$ identically. The map sends infinity to infinity and has kernel $O,(0,\pm b)$: these are precisely the poles of $X$. Equivalently the rational map of smooth projective genus-one curves preserving the origins is an isogeny, and its degree is three by the degree-three map on $x$. The Weierstrass discriminants of these displayed models are
$$
              \Delta(E)=-16 b^3 C(a,b),\qquad
              \Delta(E')=-16 b C(a,b)^3 .
$$
These follow by expanding 16 times the polynomial discriminants on their right-hand sides. In particular the two multiplicities on the critical divisors interchange, and $\Delta(E')/\Delta(E)=(C/b)^2$. These are model discriminants; minimal models at 2 or 3 need their own analysis. The incoming [ternary elliptic good-reduction table](../fermat_ternary_elliptic_good_reduction_frobenius_full_disc_table_20261212.md) uses the short-Weierstrass expression $4A^3+27B^2$; the 3-torsion marking supplies a family with free $b$ here.

For an actual tetrahedral number $t=(s^3-s)/6$, specialize $a=-1$, $b=36t^2$. The negated critical reading
$$
       -C(-1,36t^2)=4-27(s^3-s)^2=(4-3s^2)(3s^2-1)^2
$$
is the discriminant of the cubic for its centered index $s$. At primes $p>3$, a ramified tetrahedral target appears precisely when 3 is a square. The two factors describe a repeated marked root ($3s^2=1$) and its simple companion ($3s^2=4$). Thus 19 and every Fermat prime greater than 3 have no singular rational target; 37 and 61 each have two. In the former case every nonempty one-summand fiber at every $p$-power has the same number of roots as its reduction modulo $p$, by simple lifting. This agrees with the existing [exact singleton obstruction for four Pollock shapes](../hexagonal_four_thirds_pollock_cubic_prime_gate_20261208.md) and [two-tetrahedron local theorem](../fermat_bott_simplex_pollock_20261209.md). It says nothing by itself about equality to a specified positive integer.

Run `python3 -B cubic_clock_reads.py` in this directory to check the interlacing witness, the sign-system census at small widths, the finite primes and both symbolic polynomial identities.

## The same cubic on primitive Pythagorean triples and on the five solids

Use the marked rational unit-circle point $t=(u+iv)/c$ of a primitive Pythagorean triple. Its critical coordinate is $R=2-t-t^{-1}=2(c-u)/c$. Cubing gives exactly the rational map above, and sends the oriented legs and hypotenuse to
$$
        (u(u^2-3v^2),\ v(3u^2-v^2),\ c^3).
$$
The new triple is primitive: an odd prime dividing both displayed legs must divide $c$ and hence neither $u$ nor $v$. It would satisfy $u^2=3v^2$ and $3u^2=v^2$ modulo that prime, forcing $8v^2=0$. Opposite leg parities exclude two. Conversely the tree vertices with cube hypotenuse are exactly these images, up to signs and leg interchange. In the Gaussian integers the two conjugate leg sums of a primitive triple are coprime. When the hypotenuse is $c^3$, their product is $c^6$, so every Gaussian prime exponent in either sum is a multiple of six. Taking a cube root, including the unique cube root of its Gaussian unit, gives coprime conjugates with norm $c^2$, hence a primitive source of hypotenuse $c$. This is cubing on the vertex set of the ternary primitive-triple tree. It does not mean taking three child steps. For example $(3,4,5)$ goes to $(-117,44,125)$ before orientation is forgotten. [Ternary tree and prime polygons](SYNTHESIS.md)

For a spatial rotation through angle $\theta$, put $t=e^{i\theta}$, so its matrix trace is $1+t+t^{-1}$. The ninth and 27th powers have equal trace precisely when the order of $t$ divides 36. On the tetrahedron the rotation orders are $1,2,3$; on the cube and octahedron also 4 occurs. All their rotation traces agree under this particular comparison. On each of the icosahedron and dodecahedron exactly 24 rotations distinguish the powers: four nonidentity rotations on each of six order-five axes. This count follows by the six pairs of opposite vertices of the icosahedron (equivalently opposite faces of the dodecahedron), while the remaining axes have orders two and three. The two nontrivial critical readings on an order-five axis are $(5-\sqrt5)/2,(5+\sqrt5)/2$, the roots of $R^2-5R+5$. Cubing interchanges them under $R\mapsto R(3-R)^2$. This identifies a specific two-cycle among the Platonic rotation traces.

On a cyclically labeled five-set, ninth and 27th powers generate the two **complementary pentagons** from this same axis. Their unsigned steps are one and two modulo five. In the Petersen realization on two-subsets these pentagons index its two five-element vertex orbits under the five-cycle. Inside each orbit, taking powers nine and 27 as adjacency rules gives complementary cycles on its five vertices; which one is the induced Petersen cycle depends on the orbit. The six choices of subgroup are precisely the six axes above in the five-cube realization of the rotational action. [Five-set cycles, Petersen incidence and the six actual axes](SEGRE-SWITCHES.md) · [Inscribed cubes](FERMAT-CLOCK.md)

The rational invariant $R$ and the odd-prime traces use the literal critical-value polynomial. For the standard 3-torsion normal form underlying the earlier elliptic calculation see [Kozuma, A Note on Elliptic Curves with a Rational 3-Torsion](https://projecteuclid.org/journals/rocky-mountain-journal-of-mathematics/volume-40/issue-4/A-Note-on-Elliptic-Curves-with-a-Rational-3-Torsion/10.1216/RMJ-2010-40-4-1227.full).
