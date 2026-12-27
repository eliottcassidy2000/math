# From the two switches to a punctured polygon

**PROVED.** There are two independent constructions of the same rotation and reflection on the four even digits. One marks the pure dyadic factor of each shifted parent pair. The other deletes the multiplicative identity from an orbit modulo five. The latter extends to an exact test for constructibility of a Fermat polygon.

## Which address belongs to which pair?

For $a\star b=ab+a+b$ use the [exhaustive switch list](../moore57_eleven_20261227/SWITCHES.md). For $a\star b=3\cdot 2^j-1$, one of $a+1,b+1$ contains the sole factor of three and the other is $2^i$ for a unique $1\le i\le j$. Conversely these $j$ addresses recover all positive unordered pairs by taking the complementary factor. Hence the label is intrinsic to a pair. The output is needed to recover the pair from the label.

| Output | Parents | Shifted factors | Address |
|---:|---|---|---:|
| 11 | $(1,5)$ | $2,6$ | 2 |
| 11 | $(2,3)$ | $3,4$ | 4 |
| 23 | $(1,11)$ | $2,12$ | 2 |
| 23 | $(2,7)$ | $3,8$ | 8 |
| 23 | $(3,5)$ | $4,6$ | 4 |

On $E=\{2,4,6,8\}$ the first switch is $S=(2\,4)$ and the second $T=(4\,8)$. Extend by fixing unused labels. Applying $S$ first gives
$$
 TS=(2\,8\,4)(6),\qquad STS=(2\,8)(4)(6).
$$
The parent $(1,11)$ supplies the third address at 23. Six is excluded as a pure factor because it carries the odd prime. At the next output 47 a new address 16 is needed. The permutation computation composes **address** changes across different outputs.

Now use the unique even digit for each nonzero residue modulo five. Multiplication by three cycles
$$
 2\to6\to8\to4\to2 .
$$
The identity is 6. The first return on its complement, extended by fixing 6, is precisely $TS$. Inversion on all four gives $STS$, with 4 representing $-1$. Thus two Fibonacci switches realize the rotations and reflections of the three remaining addresses. Taking the next visible digit in an orbit matters. Under the [integer Collatz conjugacy](../digit_cycle_ternary_20261103/DIGITS_AND_TOWERS.md) we have $6\to20\to10\to32\to16\to8$, so 6 is transient there.

Subtracting one gives $\{1,3,5,7\}$, the units modulo eight. The moving three now read $1,7,3$, with 5 fixed. Replacing 1 by 2 gives the [prime quartet](../catalan_moore_fibonacci_20261227/QUARTET.md). The rotation becomes $(2\,7\,3)$, fixing 5. These are labelled bijections, losing multiplication. The units modulo eight have exponent two while the units modulo five have exponent four. On any four-point set a chosen origin and a labelling of the three other points identify this action with $\mathrm{GL}_2(2)$ on the binary plane. In the digit chart the origin is 6. The reflection exchanges two nonzero vectors and fixes their sum. In the [tetrahedral chart](TILINGS.md) this is also the action of a vertex stabilizer on the other three vertices.

## The first three Fermat numbers give one cycle with both quotients

Let $F_j=2^{2^j}+1$, $j\ge1$, and $M=F_j$. The following conditions are equivalent.

1. $M$ is prime.
2. The regular $M$-gon is straightedge-and-compass constructible.
3. The multiplication table arrow $x\mapsto3x$ has one cycle on the nonzero residues modulo $M$.
4. $3^{(M-1)/2}=-1\bmod M$.

For 1 and 2 use the [Gauss–Wantzel criterion](https://mathworld.wolfram.com/ConstructiblePolygon.html) and $\prod_{i<j}F_i=F_j-2$, which makes distinct Fermat numbers coprime. A composite Fermat number cannot be a product of other Fermat primes. For a prime $M$, $M\equiv5\bmod12$, so quadratic reciprocity gives $(3/M)=-1$. Euler's criterion proves 4. In turn 4 forces the order modulo every prime divisor $p$ to equal $M-1$, since it divides this power of two but not its half. Thus $p\ge M$, proving primality and the full cycle. Conversely 3 forces every nonzero residue to be a power of the unit 3, so $M$ is prime. This is the usual Pépin criterion expressed by an orbit. For $F_0=3$ the base 3 is unusable.

When these conditions hold, remove $1$ from the orbit and join across the gap. Identify $3^r$, $1\le r\le M-2$, with $r-(M-1)/2\bmod(M-2)$. The new step is $+1$ even across the removed label. Multiplicative inversion is negation and fixes the origin $-1$. The underlying graph is the degree-two Moore cycle of odd order
$$
 M-2=\prod_{i<j}F_i .
$$
In particular at $M=17$ the resulting **15-cycle** has both a 3-cycle and a 5-cycle as canonical quotients. Their joint labels are bijective by the Chinese remainder theorem, with step $(1,1)$. Reflection on the 5-cycle has a fixed class and two exchanged pairs. Reflection on the 3-cycle has a fixed class and one exchanged pair. If the pentagon is marked at zero, collapse $\{1,2\}$ to $1$ and $\{-1,-2\}$ to $-1$. This gives the same $2|1|2$ map of reflected sets as the [Petersen construction](TILINGS.md). It does not preserve every edge. The individual maps $C_{15}\to C_3,C_5$ do preserve steps.

On the five known [Fermat primes](https://mathworld.wolfram.com/FermatNumber.html) another reflection reverses their order. Its fixed member is 17 and the paired members satisfy $v_2(F_j-1)v_2(F_{4-j}-1)=16$. This symmetry depends on the chosen five indices. Any odd initial segment has an order reversal. In particular this symmetry cannot exclude further primes.

**A geometric failure test.** In the labelled regular candidate polygon multiplication by 3 sends a vertex angle to its triple. For a composite $M$ the gcd with $M$ never changes, so vertices of different gcd cannot lie on one orbit. At $F_5=641\cdot6700417$, $3^{2^{31}}\equiv357\bmod641$, excluding the required half-turn. The [Berggren ray](../platonic_fermat_berggren_overlap_20261206/README.md) still gives a primitive right triangle with that hypotenuse. Also every prime divisor of $F_j$ has $\operatorname{ord}_p(2)=2^{j+1}$ by the same half-turn argument with base two, so each is a primitive divisor of $2^{2^{j+1}}-1$ in the sense of Zsigmondy. Such a divisor need not exhaust $F_j$. A proof that only five Fermat primes exist would have to exclude the full 3-orbit for **every** $j\ge5$.

## Signed dynamics and the limits of the three-to-five comparison

For $A_\pm(x)=3x\pm1$ on odd-modulus residue tables the change of coordinates $h_\pm(x)=2x\pm1$ gives $h_\pm A_\pm=3h_\pm$. Thus the polygon test applies verbatim to each affine rule off its fixed point. A full integer Collatz path also uses parity and halving.

For the [ghost copies](../moore57_overlap_20261227/FRUIT.md#real-and-imaginary-copies-of-the-two-signed-maps) take **unshortened** $C_-(n)=n/2$ on evens and $3n-1$ on odds. Negation gives the negative $3n+1$ trajectories. The first three Fermat primes enter three distinct cycles. The entries in the table are at the first periodic term.

| Start | Transient steps | Period | Entry | Least cycle value |
|---:|---:|---:|---:|---:|
| 3 | 3 | 2 | 2 | 1 |
| 5 | 0 | 5 | 5 | 5 |
| 17 | 0 | 18 | 17 | 17 |
| 257 | 76 | 18 | 122 | 17 |
| 65537 | 221 | 18 | 122 | 17 |
| 4294967297 | 504 | 18 | 74 | 17 |

The period-five orbit $5,14,7,20,10$ itself gives a pentagon. In the first five rows the map to cycles has fibre sizes $1,1,3$, so it cannot be the $2,1,2$ map under any relabelling. The same entry 122 for both extra primes is stronger than membership in the same cycle. Even the composite control shares that cycle. This table concerns those six starts only.

## Which two-dimensional constructions give a pentagon?

The equality $1+2+2=5$ is the radius-two ball count in a degree-two graph with no triangle or square. Closing the two free ends produces $C_5$. For Pollock fix the integer $n$ and let $r_5(n)$ count its **ordered** representations by five tetrahedral numbers including zero. Rotate the five slots. Every nonconstant orbit is a pentagon under one-step rotations because five is prime, and the only fixed possibility has five equal terms. Consequently
$$
 r_5(n)\equiv [n=5T_j\text{ for some }j\ge0]\pmod5,\qquad T_j=\binom{j+2}{3}.
$$
For $n$ outside that exceptional list Pollock asks for at least one such pentagon. Divisibility permits zero. The [square-border construction](FIGURATE.md) gives controlled families of nonempty orbits.

At the right-triangle root $3^2+4^2=5^2$, the fifth roots of unity give an actual regular pentagon, and the [ternary tree in the two Euclid coordinates](../platonic_fermat_berggren_overlap_20261206/README.md) retains arithmetic ancestry. Branching degree three alone does not specify the five-cycle. The cusp $y^2=x^3$ has parametrization $(t^2,t^3)$, so its link on the unit sphere in $\mathbb C^2$ winds twice and three times on a product of circles at the unique radius $r>0$ with $r^4+r^6=1$. On this trefoil the level set of a fixed phase of $xy=t^5$ has five cyclically ordered points. The chosen monomial matters. On the smooth curve $y^2=x^3+1$ the visible point $(2,3)$ instead has order six by $2P=(0,1)$ and $3P=(-1,0)$. Remove the identity from this six-cycle of translation by $P$. First return now gives a five-cycle with negation fixing $3P$ and exchanging the two pairs $P,5P$ and $2P,4P$. This repeats the polygon operation on the elliptic curve without requiring five-torsion.

Finally with $\Delta_j=j(j+1)/2$, $\Delta_{2j-1}=j(2j-1)$ counts ordinary hexagonal numbers, $1+6\Delta_j$ counts centered hexagons by rings, and $\Delta_j+\Delta_{j-1}=j^2$ joins the two triangles of a square. Gaussian and Eisenstein lattices have respectively four and six unit directions, with triangular and hexagonal drawings dual in the second case. For $\mathbb Q(\sqrt{-23})$ there are just two units by the norm $x^2+xy+6y^2$. The [three reduced forms and the parent sums](../moore57_eleven_20261227/SWITCHES.md#a-norm-separates-sums-from-products) concern equivalence of forms, a different operation from rotating a lattice.

**FINITE-EXACT.** Run `python3 -B check_addresses.py` for the two permutations, the six Fermat controls and explicit square-sum paths at 15 and 23. The [output](check_addresses.out) records each path. [THM-4851, square-sum prehistory](../../../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md) gives the first cycle at 32. At 33 the first possible distinct pair summing to 64 is $31+33$, and the [cycle splice](../moore57_overlap_20261227/check_squares.py) uses it. The square-sum edges are undirected, with no intrinsic comparison orientation.

## Opposite quadratic terms with the same fourth-order correction

**PROVED for the following explicit choice of equations.** The two equations were not specified, so use the real and imaginary even parts of a single deformation of the [MRB constant](https://mathworld.wolfram.com/MRBConstant.html). This choice separates the [four-phase derivative idea](../../../research/gauss-burns-mrb-four-phase-derivatives-and-zeros.md) from the particular deformation used there. Put $a_n=\log(n)/n$,
$$
 M(z)=\sum_{n\ge2}(-1)^n(e^{z a_n}-1),\quad
 L_k=\sum_{n\ge2}(-1)^n a_n^k.
$$
Then $M(1)$ is MRB. Subtract the linear term inside the series. The remainders are locally uniformly $O(a_n^2)$ and the alternating linear coefficient converges, so $M$ is entire. Define the paired readings
$$
 H(t)=M(t)+M(-t),\qquad C(t)=M(it)+M(-it).
$$
For real $t$ the equations are
$$
 H(t)= L_2t^2+L_4t^4/12+O(t^6),\qquad
 C(t)=-L_2t^2+L_4t^4/12+O(t^6).
$$
Both coefficients are positive before the sign change. For $k=2,4$ the alternating partial sum through $n=5$ is above $1/10000$ by rational bounds for $\log n=2\operatorname{atanh}((n-1)/(n+1))$ in [the checker](check_addresses.py). The remainder starts positive and decreases in absolute term size. Thus the sum cancels the quadratic defect, retaining exactly exponents $0\bmod4$. The difference retains exactly exponents $2\bmod4$. This is a direct moment filter, related in purpose to the [moment hierarchy](../mrb_zero_transport_variance_and_moment_hierarchy_20261210.md).

There is also an elementary polygon test for that same cancellation. At angle $t$, the trace of a planar rotation is $2\cos t$ and that of the determinant-one stretch with factors $e^{\pm t}$ is $2\cosh t$. Their product is $4-t^4(2/3)+O(t^8)$ while their sum is $4+t^4/6+O(t^8)$. In particular the sum and product separate at order four, even though both lose the quadratic term. This analytic comparison does not supply the incidence constraints on the Moore matchings.
