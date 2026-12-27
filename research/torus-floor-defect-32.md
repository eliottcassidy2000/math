# The floor defect 32 and two prime-to-square tournament flips

**PROVED, with finite steps marked below.** The size 15, the prime 23
and the first square-sum cycle size 32 arise together in an exact
inverse problem. Requiring $p+2$ to be a square gives exactly two
pairs $(23,25)$ and $(1367,1369)$ over all odd inputs whose floor
defect is a power of two.
A single arc flip realizes each pair, but the fixed $6Q\pm H$
construction cannot even hit 1367 separately.

## What the floor defect measures

Use the [paired floor sums](torus-eleven-cycle.md#2-keep-the-pairs-in-the-three-floor-sums)
at odd $n\ge3$. Write $T_n=\binom{n-1}{2}$ and
$$
 F(n)=\sum_{j=1}^{n-1}\lfloor j^3/n\rfloor,\qquad
 P(n)=\sum_{i,j=1}^{n-1}\lfloor ij/n\rfloor,\qquad
 B_n=\sum_{y=1}^{2T_n}\lfloor\sqrt[3]{ny}\rfloor .
$$
Here $B_n$ denotes the inverse cubic total, called $H_3$ in the
[floor reciprocity note](../05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md).
The earlier paired $B_j$ for the multiplication table sum to $P(n)$.
For a prime $p$, $B_p/T_p=(3p-5)/2$ and $P(p)/T_p=(p-1)/2$.

Define $Z=\#\{1\le i,j<n:n\mid ij\}$ and
$R=\#\{1\le i<n:n\mid i^3\}$. Summing the paired identities gives
$$
 \Delta(n)=4P(n)-F(n)-B_n=2Z-R,\qquad
 Z=\sum_{i=1}^{n-1}(\gcd(i,n)-1).
$$
Thus $\Delta(15)=4\cdot645-728-1820=32=B_{23}/T_{23}=7392/231$.

In fact **15 is the unique odd input with defect 32**. Each nonzero
cube root of zero contributes a distinct pair to $Z$, namely
$(i,i^2\bmod n)$ if $i^2\not\equiv0$ and $(i,i)$ otherwise. Hence
$\Delta\ge Z$. At composite $n=ab$ with $3\le a\le b$, taking nonzero
multiples of $a$ and $b$ in the two coordinates gives
$$
 Z\ge(a-1)(b-1)\ge 2(n/3-1),
$$
where the final difference is $(a-3)(b-3)/3$. This leaves $n\le51$.
The odd composites through 51 have defects in order
$6,32,48,28,48,80,96,96,198,66,128$. Primes have defect zero.

## The physical signed counts

For a tournament $D$ of order $m\ge1$, write $H=H(D)$ for the number
of directed Hamiltonian paths, $H(\varnothing)=1$, and
$$
 Q=\sum_{X\subseteq V(D)}H(D[X])H(D[V(D)\setminus X]).
$$
[THM-5111, synchronized strong grafts](../01-canon/theorems/THM-5111-synchronized-strong-graft-windows-and-prime-euclid-boundary.md)
and the [one-arc bouquet](../05-knowledge/results/chanpak_mixed_defects_20261115/ARC_PORT.md)
give two strong tournaments of order $m+4$ differing in one arc with
counts $6Q-H,6Q+H$.

For $m\ge2$, the $2^{m-1}$ complementary pairs of subsets each contribute
twice an odd product by Rédei. Thus $4\mid Q$ and
$$
                6Q\pm H\equiv\pm H\pmod{24}.
$$
At $m\ge3$ the [doubled odd-cycle formula of THM-4756](../01-canon/theorems/THM-4756-forward-step-polynomial-mod-3-is-h-times-eulerian.md)
gives a further bit. If $c$ counts spanning directed odd cycles up to
rotation, $Q\equiv4c\pmod8$ and $6Q\pm H\equiv24c\pm H\pmod{48}$.
Indeed each disjoint family of $k$ odd cycles covering $s$ vertices
contributes $4^k2^{m-s}$ to $Q$. Only a single spanning cycle can
contribute modulo 8. For odd $m$ one can read $c$ from endpoint counts
by summing paths that admit a closing edge and dividing by $m$.

At $H=1$, $x_-=6Q-1$ and $x_+=6Q+1$ satisfy
$(x_-+1)/6=(x_+-1)/6=Q$. Their residues are $7,1$ modulo 8
precisely for $4\mid Q$. Recovering an integral multiple of four in
this way is weaker than realizing it, since $H=1$ forces a transitive
tournament and then $Q=2^m$. Indeed a nontransitive tournament contains
a directed triangle, which contributes 2 beyond the empty family in
the odd-cycle formula for $H$.

**All odd inputs.** Require $\Delta(n)$ to be a power of two and
$$
 \Delta(n)=(3p-5)/2,\qquad (p,p+2)=(6Q-H,6Q+H)
$$
for a common module. The only solution in the numerical parameters
is $(n,\Delta,p,m)=(15,32,23,2)$. The gap forces $H=1$, so
$\Delta=9\cdot2^m-4$. At $m=1$ this is 14, and for $m>2$ it is
four times an odd number greater than one. At $m=2$ it is 32, giving
the actual flip $23\to25$.

## All odd inputs with a square successor

**PROVED with FINITE-EXACT checks.** Suppose $n\ge3$ is odd, $\Delta(n)$
is a power of two and $p=(2\Delta(n)+5)/3$ is an integer. Then $p+2$
is a square if and only if one of the following rows holds. Primality
of $p$ and the semiprime shape of $n$ both follow.

| $n$ | $\Delta(n)$ | $p$ | $p+2$ | $(p+1)/6$ |
|---:|---:|---:|---:|---:|
| 15 | 32 | 23 | $5^2$ | 4 |
| 771 | 2048 | 1367 | $37^2$ | 228 |

**A Pell equation.** Write $\Delta(n)=2^k$. Integrality modulo 3
forces $k$ odd. Put $m=(k+1)/2$. Then $p+2=z^2$ with $z>0$ becomes
$$
                   x^2-3z^2=-11,\qquad x=2^m.
$$
Take $u=2+\sqrt3$ and define
$x_j+z_j\sqrt3=(1+2\sqrt3)u^j$ for all $j\in\mathbb Z$.
Every possible first coordinate has the form $\pm x_j$. Indeed,
if $z\ge3$, then $z<|x|<2z$. Multiplying by $u^{-\mathrm{sgn}(x)}$
keeps the norm, changes the second coordinate to $2z-|x|>0$ and
reduces the first absolute value to $\bigl|2|x|-3z\bigr|<|x|$. Thus one reaches
$z=2$, $x=\pm1$. The second seed $-1+2\sqrt3$ is the negative
conjugate of the first, and conjugation inverts $u$.

**Two short modular tests.** Use $x_0=1,x_1=8$ and
$x_{j+2}=4x_{j+1}-x_j$. Iterating 128 times gives
$$
\begin{array}{c|c|c}
\text{modulus}&(x_{128},x_{129})&\text{observation}\\\hline
256&(1,8)&x_j=0\text{ only at }j=29\text{ in }[0,127]\\
127&(1,8)&x_{29}=81
\end{array}
$$
The recurrence is invertible, so both tests hold at negative indices
as well. For $m\ge8$ the first forces $j\equiv29\pmod{128}$. The
second would require $2^m\equiv\pm81\pmod{127}$. This is impossible
since $2^7\equiv1$ and neither $81$ nor $46$ is among the seven
powers $1,2,4,8,16,32,64$.

For $1\le m\le7$ the possible values of $(4^m+11)/3$ are
$5,9,25,89,345,1369,5465$, leaving $m=2,3,6$. Hence
$\Delta\in\{8,32,2048\}$. The earlier bound gives $n\le3075$.
Computing $2Z-R$ for every odd $n$ through this limit leaves only
$(15,32),(771,2048)$, as asserted. This final test uses the full
zero-product and cubic-root counts, including repeated factors.

## Why Fermat primes occur

For distinct odd primes $r,s$ the nonzero zero-product pairs modulo
$rs$ form two rectangles, according to which coordinate is divisible
by $r$. There are no nonzero cube roots of zero. Hence
$$
                    \Delta(rs)=4(r-1)(s-1).
$$
For $r^2$ the defect is $(r-1)(2r-3)$, with an odd factor greater
than one. Consequently among **all odd semiprimes** the conditions
that $\Delta$ be a power of two and $p=(2\Delta+5)/3$ integral are
equivalent to
$$
 n=3F_t,\qquad F_t=2^{2^t}+1\text{ prime},\quad t\ge1.
$$
Indeed both prime factors must be Fermat primes, since an odd divisor
greater than one in the exponent of $2^a+1$ gives a factorization.
The congruence $\Delta\equiv2\pmod3$ forces exactly one factor to be 3.
The converse follows by substitution. Here
$$
 \Delta=2^{2^t+3},\qquad p=(2^{2^t+4}+5)/3.
$$
For $t\ge2$ both are controlled by the fourth power $u^4$ with
$u=2^{2^{t-2}}$, since $n=3(u^4+1)$ and $\Delta=8u^4$.

For even $t\ge2$ the exponent $2^t+4$ is 2 modulo 6.
Reduction modulo 9 makes $p>3$ divisible by 3. For odd $t$ the exponent
is 0 modulo 6, so $p\equiv-1\pmod3$ and
$(p+1)/6=4(2^{2^t+1}+1)/9\equiv4\pmod8$.

The semiprime hypothesis is essential to the Fermat parameterization.
For $n=16395=3\cdot5\cdot1093$ the defect is $2^{17}$ and $p=87383$
is prime, with $p+2$ nonsquare. The Pell test covers such inputs as
well and assumes no bound on the number of Fermat primes.

## Why the prime-3 polynomial at level 11 occurs here

On the sum-zero space let $A$ be the adjacency matrix of the
[eleven torus rotations](torus-eleven-cycle.md#all-powers-of-the-good-prime-3-from-directed-walks)
with square steps, and $S=A-A^T$. Then $A+A^T=-I$,
$A^2+A+3I=0$, $AA^T=3I$ and $S^2=-11I$. Thus
$$
 (2^m I+S)(2^m I-S)=(4^m+11)I=3(p+2)I .
$$
In particular the Pell test asks for a scalar equal to three times
a square in this operator norm. At the two surviving values
direct multiplication gives
$$
 8I+S=-A(2I+A)^2,\qquad
 64I+S=A^T(5I+3A)^2 .
$$
The norm of $aI+bA$ is $a^2-ab+3b^2$. The tuples $(2,1),(5,3)$
are $(F_{j+1},F_j)$ at $j=2,4$ for $F_0=0,F_1=1$. For even $j$
Cassini gives norm $4F_j^2+1$, hence 5 and 37 in these two cases.
The next tuple $(13,8)$ has norm 257, but $3\cdot257^2-11=198136$
is not a power of two. The Pell restriction on the other coordinate
is essential. The [Hamiltonian transfer](torus-eleven-wedge.md)
uses the same $S$ with a corrected multiplier.

## A single flip outside the two signed formulas

**FINITE-EXACT with an all-order exclusion.** Even allowing either
sign alone, no nonempty tournament $D$ realizes $1367=6Q\pm H$.
The [two-slot bounds](../05-knowledge/results/chanpak_pair_line_census_20261115/PROOF.md)
are $Q\ge2^m$ by the colorings and $Q\ge(m+1)H$ by cutting paths.
At $m\ge8$ the lower bound $(6-1/(m+1))2^m$ already exceeds 1367.
At $m=7$, $H\le29$ and the mod-24 test leaves $H=1,25$ for the
minus sign or $H=23$ for plus. The transitive case has $Q=128$.
The pairs $(25,232),(23,224)$ at this odd order both violate $Q\equiv-H\pmod3$,
by THM-4756 above. All labelled tournaments of orders 1 through 6
are covered by the checker.

Yet reversing $3\to1$ on the following nine vertices realizes the
exact step $1367\to1369$. Row $i$ has bit $j$ set for $i\to j$,
numbering from zero.

    246 176 162 327 396 472 150 8 199
    246 184 162 325 396 472 150 8 199

Both tournaments are strong. Direct permutation counting and subset
recursion agree. Thus a fixed signed construction can miss an actual
unit step even at a prime selected by the same floor test. General
Chan–Pak coverage remains **OPEN**.

## The square-sum graph at these three sizes

On $1,\ldots,N$ join distinct integers with square sum.
[THM-4851, square-sum cycle thresholds](../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md)
and [THM-5271, part C](../01-canon/theorems/THM-5271-the-count-is-a-potential-on-the-flip-metagraph-the-seam-ladder-implies-chan-pak-the-microcosm-3-1-6-1-21-the-square-sum-cycle-at-32-and-the-order-10-near-join-reach.md)
give the first nontrivial path at 15, three paths up to reversal at 23, and the
first cycle at 32, unique up to reversal and rotation. The 32-cycle
uses $8-1-15$. Its vertex 32 has exactly two possible neighbors,
$4=36-32$ and $17=49-32$. So removing 32 leaves a Hamiltonian path
from 4 to 17 at order 31, and every such path closes uniquely.
This endpoint condition explains what changes when 32 enters.
The [multiples-of-four matching](../05-knowledge/results/moore57_overlap_20261227/SQUARES.md#where-32-uses-both-sides-of-the-prime-quartet)
is also visible. Multiplying the labels by 4 preserves square adjacency
in both directions. At $32=4(3+5)$ the four edges on multiples of four
with sum $36=4(2+7)$ all occur on the unique cycle. The
floor comparison by itself does not prove Hamiltonicity.

Run `python3 -B 04-computation/experiments/torus_floor_defect_32.py`.
The [checker](../04-computation/experiments/torus_floor_defect_32.py)
and [output](../04-computation/experiments/torus_floor_defect_32.txt)
include the literal floor sums at odd sizes through 151, the Pell
residues and inverse search through 3075, the signed formula exclusion,
both strong flips and the three square-sum graphs.
