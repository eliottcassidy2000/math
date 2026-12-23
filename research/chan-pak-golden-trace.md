# The movable four, a golden quintic and two independent tilings

**PROVED.** The strong four-vertex tournament $C$ of outgoing masks
$(2,12,9,1)$ is the smallest nonsquare slot profile whose square class is
fixed by the positive golden trace quintic. The resulting square has a
two-factor tiling interpretation. Retaining the positions of the dimers
gives actual paired Chan–Pak witnesses. Evaluating the formal composition
alone can introduce spurious prime obstructions.

## Square classes of the complete slot polynomial

Write $P_T(x)$ for the [ordered-slot polynomial](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember)
of a tournament, allowing empties. By the odd-cycle formula from [Grinberg–Stanley](https://arxiv.org/abs/2307.05569),
[THM-002](../01-canon/theorems/THM-002-ocf.md), assigning each vertex to
one of $x$ slots and applying the formula inside each slot gives
$$
 P_T(x)=\sum_{\mathcal C}2^{|\mathcal C|}
 x^{|T|-\sum_{D\in\mathcal C}(|D|-1)},
$$
over vertex-disjoint collections of directed odd cycles of length at least
three. Each chosen cycle is monochromatic, and all remaining vertices are
free. This proves the polynomial identity by evaluation on positive
integers. In particular $P_T$ is monic and $P_T(x)\equiv x^{|T|}\pmod2$.
The two directed triangles of $C$ give
$$
                 P_C(x)=x^2(x^2+4),\qquad (P_C(1),P_C(2))=(5,32).
$$

Take $x=r-r^{-1}$ and odd $m\ge3$. Let
$L_m(x)=r^m-r^{-m}$, $U_m(x)=(r^m+r^{-m})/(r+r^{-1})$.
These are the odd terms of the Lucas and Fibonacci polynomial sequences,
respectively, with recurrence $S_{j+2}=xS_{j+1}+S_j$ and initial
values $(2,x)$ and $(0,1)$. Then
$$
 \begin{aligned}
 L_m(x)^2+4&=(x^2+4)U_m(x)^2,\\
 P_C(L_m(x))&=P_C(x) M_m(x)^2,\qquad
 M_m(x)=L_m(x)U_m(x)/x=F_{2m}(x)/x ,
 \end{aligned}
$$
where $F_j$ denotes the Fibonacci polynomial. For $m=5$, $L_5(x)=D_5(ix)/i$
with $D_5$ from the [archived trace quintic](../05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md).
In particular
$$
 L_5=x(x^4+5x^2+5),\quad
 U_5=x^4+3x^2+1=(x^2+\varphi^2)(x^2+\varphi^{-2}),
 \quad\varphi=(1+\sqrt5)/2 .
$$
Here the golden ratio occurs both as the positive parameter $r$ at $x=1$
and in the branch factor $U_5$. The scalar evaluations give
$(L_5(1),L_5(2))=(11,82)$ and $(U_5(1),U_5(2))=(5,29)$.

**Classification.** For any real monic polynomial $P$ and any one fixed
odd $m\ge3$, $P(L_m)/P$ is a square in $\mathbb C(x)$ exactly when
$P=Q^2$ or $P=(x^2+4)Q^2$ for a real monic polynomial $Q$.
Indeed the derivative $L_m'=m U_m$ follows by differentiating in $r$.
The only possible critical values are therefore $\pm2i$.
Let $S$ be the finite set of odd-multiplicity roots of $P$. If the ratio
is a square, the odd-multiplicity roots of $P(L_m)$ are exactly $S$.
Each value in $S$ outside $\{\pm2i\}$ has $m$ distinct simple preimages.
Each exceptional value has at least one preimage of odd multiplicity
since $m$ is odd. The preimage sets of distinct values are disjoint.
The cardinality constraint excludes every nonexceptional value.
Conjugation leaves either both exceptional values or neither, proving
necessity. The identity for $L_m^2+4$ proves sufficiency.

A nonempty tournament has $P_T(0)=0$, so the nonsquare case requires
at least degree four. At degree four it forces precisely $P_C$.
In particular the quartic is forced by the square-class property even
before asking for the two numerical readings. The same condition
survives ordinal products of such profiles since the polynomials multiply.

**Boundary.** The formal composition at five is not a tournament slot
polynomial. Modulo two it is $x^{20}+x^{12}+x^4$, forbidden by the
odd-cycle formula. Although
$(P_C(11),P_C(82))=(5\cdot55^2,32\cdot1189^2)$ is primitive, this
calculation alone gives no strong board at the specified readings.
At seven $\gcd(M_7(1),M_7(2))=13$, so both formal coordinates are
even divisible by $13^2$.

## Keep the positions before evaluating the square

A tiling of length $d=2m-1$ by monomers and dimers has at least one
monomer. Weight each monomer by $x$ and each dimer by one. Its partition
polynomial is $F_{2m}(x)$ by splitting at the final tile. Thus $M_m^2$
counts **two ordered tilings**, removing one power of $x$ from each.
The formal composite sums the slot polynomials of $C$ followed by
chains of varying lengths, remembering multiplicities of presentations.
The following different operation keeps the discarded tile positions.
Restore the two powers of $x$, replace each dimer by an actual $C$ and
separate the two tiled words by one additional $C$. Each monomer becomes
a singleton. These are ordinary ordinal words. Their total slot polynomial
as a sum over the two independent tilings is
$$
 P_C(x)\left(\sum_{j=0}^{m-1}
       \binom{d-j}{j}x^{d-2j}P_C(x)^j\right)^2 .
$$
For a fixed total $t$ of dimers the counts of $C$ and singletons are
$b=t+1$ and $s=2d-2t$. Use the two singleton roots and the four fixed
appendages of the [paired construction](chan-pak-paired-central-sieve.md#1-intact-blocks-that-multiply-the-two-summands-by-seven).
Place the movable blocks after the respective roots and before the
fixed appendages. Every split yields exactly
$$
              N_t=2629\cdot 5^{t+1}
                    +662336\cdot 2^{4m+4+3t}
              \qquad\text{and}\qquad 7N_t.
$$
Indeed the coefficients of the two summands scale independently
by $5^b$ and $32^b2^s$. Neither scaling requires an averaged hit.
All allocations preserve both port gcds and content one, since the
fixed second counts $16,1048,41396,4424$ are units at five and the
ordinary two-slot readings of the final inputs are twice their
second port coordinates. Oddness and the coprimality tests of the
paired construction give the rest. The two left coordinates recover
the two numbers of blocks assigned there, giving $(b+1)(s+1)$
distinct ordered pairs of primitive ports in each lane.

With all movable blocks on the left, each different word produces a
different unmarked strong tournament. Before reversal the two roots
are the original source and sink. After reversal the arc from a vertex
of outdegree one to a vertex of indegree one uniquely identifies them.
Indeed a middle vertex of outdegree one has its only arc to the
original sink, which has indegree greater than one. The original source
has outdegree greater than one. Reversing the identified arc restores
the ordered strong components, hence the word after removing the fixed
prefix and suffix. Each middle vertex forms a triangle with the two
roots, proving strength. The separating $C$ is recoverable at tile
weight $d$, counting $C$ with weight two. Thus the two tilings give
$$
         [y^t]\left(\sum_{j=0}^{m-1}\binom{d-j}{j}y^j\right)^2
$$
different hosts. Dropping the separator constraint gives
$\binom{s+b}b$ by allowing all component orders at the very same
height. This also explains the failure of sparse height coverage
from raw word entropy. The paired tilings give $F_{2m}(1)^2$ hosts
at just $2m-1$ different base heights, which are strictly increasing
in $t$.

**FINITE-EXACT.** The two examples below have certified prime bases.
Each column of witness bounds applies to each of $N_t$ and $7N_t$.

| $m$ | $t$ | $N_t$ | Tiled hosts | All-word hosts | Port pairs |
|---:|---:|---:|---:|---:|---:|
|5|2|711177865069489|106|680|60|
|7|9|381810708837665973176093|15792|43758|99|

The second prime illustrates why the common factor in the formal
composition at seven cannot be applied to individual realized words.
No infinitude of prime bases is asserted.

Run `python3 -B 04-computation/experiments/chan_pak_golden_trace.py` with
PARI/GP installed. The [checker](../04-computation/experiments/chan_pak_golden_trace.py)
checks the four appendages, the movable block, the polynomial identity
through odd index 51, the two prime certificates via GP's isprime and
all port allocations of the displayed examples.
