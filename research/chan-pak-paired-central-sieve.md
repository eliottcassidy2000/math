# Many common base integers with large centered fibers in both lanes

**PROVED using the fixed-alphabet and digit estimates linked below.**
There is a constant $\eta>0$ such that for all sufficiently large $X$
at least $X^{0.629}$ different odd $N\in[X,2X]$ have both properties.

* No prime $\le X^\eta$ divides $N$.
* At **each** of the exact integers $N,7N$ there are at least
  $X^{0.258}$ distinct ordered pairs of primitive rooted ports with
  $G=1$ on both inputs, and at least $X^{0.258}$ nonisomorphic strong
  tournaments with that Hamilton count. The orders are $O(\log X)$.

Here a port $(h,u)$ records the Hamilton count and the number of
ordered two-path splits with the first possibly empty and the second
starting at the root. Primitivity means $\gcd(h,u)=1$. For the
[one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale),
the count at target $Z$ is centered when
$e=(b-(Z-2uv)/h)/2=0$ for the two **final** ports $(h,u),(b,v)$.
The inputs below need not be strong. The blocks appended to the
rooted inputs remain homogeneous in the joined tournament.
We count distinct right **ports**, allowing repeated second coordinates.

The [one-apex zero-fiber bound](chan-pak-zero-fiber.md) produces
many rough targets separately. The [multiplicative transfer](chan-pak-exact-multiplicity.md)
preserves exact summands but its finite product alphabet alone gives
very few different targets. The extra freedom here is to scale the
two summands exactly while leaving **both** underlying ports variable.
The other essential point is an upper sieve for the number of edges
lost on deleting an imprimitive vertex. A vertex density alone would
give an error larger than the surviving edge count.

## 1. Intact blocks that multiply the two summands by seven

For an ordinary tournament $C$ put $(g,f)=(P_C(1),P_C(2))$, where
$P_C(j)$ counts covers with $j$ ordered slots allowing empty slots.
Appending $C$ by ordinal sum to a rooted input of port $(h,u)$ gives
$(gh,fu)$, retaining the old root. Each slot may continue in $C$.
The full slot counts also multiply by $P_C(j)$. Use these appendages.

| target | left $(g,f)$ | right $(g,f)$ |
|---|---:|---:|
| $N$ | $(1,16)$ | $(2629,41396)$ |
| $7N$ | $(77,1048)$ | $(239,4424)$ |

The first block is a chain of order four. The others have orders
nine, seven and eight, respectively. Their binary arc lists are
in the [certificate](../04-computation/experiments/chan_pak_paired_central.py).
Write $A=2629=11\cdot239$ and $D=662336=64\cdot79\cdot131$.
Then $77\cdot239=7A$ and $1048\cdot4424=7D=7\cdot16\cdot41396$.
Thus **every** pair of underlying ports $(h,u),(b,v)$ gives answers
$$
               N=Ahb+2Duv,\qquad 7N=7Ahb+14Duv .             \tag{1}
$$
The factor seven lands on opposite sides in the two product terms.
Putting both factors on the same side would destroy primitivity.
In the product coordinates $(hb,uv)$ this is the zero-determinant
case of Cramer's rule, with proportional answers. It is compatible
for every continuation. In the actual port coordinates, primitivity
will instead give uniqueness on a line.

If the two cores are strong, the joined host is strong. After the
reversal the left root can reach the whole left side, then the right
side via the appended sink. Every left vertex can get to the right
root. The right side has its strong core last after taking converse,
so every right vertex can get to that root and cross back. All
appended blocks avoid the endpoints of the reversed arc.

**FINITE-EXACT.** For example use single source roots followed by
$j$ and $4-j$ transitive vertices, $0\le j\le4$, before the table.
There are five distinct primitive port pairs at each of
$21197381$ (prime) and $148381667$. The checker uses subset counts
on the inputs, tests both gcds and the strong joins, and uses trial
division on the base integer.

## 2. Two large libraries with a long free suffix

Let $T=\sqrt{X/(2D)}$. On each side use the
[fixed-modulus box construction](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box)
in the box $T\le u\le1.1T$, $0.8\le h/u\le0.9$ and similarly for
$(b,v)$. Thus (1) is in $[X,2X]$ in its first lane. Put
$$
 \mathcal P=\{5,13,19,23\},\quad\mathcal F=\{17,37,61\},\quad
 S=\mathcal P\cup\mathcal F\cup\{3,7,11,79,131,239\}.
$$
Use fixed modulus the product of $S$. At all these places ask for
$(h,u)=(1,1)$ and $(b,v)=(1,1)$ except $b=2$ at 37. These are
permitted unit choices in the box construction, including equal
coordinates on $\mathcal P$. The exception avoids $37\mid A+2D$.
The table and direct reduction show that $N$ is a unit throughout
$S$. We will also ask that the core's ordinary $K=P(2)$ be a unit
at $7,11,239$ on each side.

Here are the changes to the box proof. Use the same fixed guards,
initial tags, equal-composition alphabet with $B$ choices per block
of two-slot product $M_0$, and $r=\lceil k/\sqrt{\log(k+2)}\rceil$
neutral copies. In place of the short free suffix take $l=\lfloor
\epsilon k\rfloor$ free bits for a sufficiently small **fixed**
$\epsilon>0$. As there, choose $k$ maximal with $F2^l\le0.1T/8$,
where $F$ is the two-slot product before the suffix. The ordinary
product there is denoted by $g$. The initial tag adjustment changes
neither product. Since $\log B/\log M_0>1.258$, choose $\epsilon$
small enough that
$$
 \log T=k(\log M_0+\epsilon\log 2)+o(k),\qquad
 L=B^k(r+1)2^l\ge X^{0.629+\xi}                              \tag{2}
$$
for some $\xi>0$. The scale estimate uses the bounded successive
ratios of $F2^l$. The ratio $g/F$ still decreases exponentially.

Count **all** $L$ choices before imposing the tests. Fix the positions
of the $j$ edits to be the first $j$ neutral letters for $0\le j\le r$.
The last string runs over the same aligned interval of $2^l$
consecutive positive integers $q$ with
$[qF,(q+1)F]\subset[T,1.1T]$, encoded by complemented low-first bits.
In particular $u=Fq+u_{\rm before}$ with $1\le u_{\rm before}\le F$.
The first and last guards and the endpoint bits still give strong
cores. The [two-reading proof](chan-pak-primitive-port-growth.md#why-the-resulting-ports-are-different)
still separates the middle words. Its error after removing a common
prefix is $O(k(65/976)^r)$ since the suffix has $O(k)$ sites.
Equality recovers $q=\lfloor(u-1)/F\rfloor$, and at fixed middle
word and $q$ the height changes by $-2g/65$ per edit. Thus distinct
raw choices already give distinct ports. No counting of labels
is needed.

## 3. Uniform local tests before deleting vertices

For clarity we give the distribution details used in both sieve
directions. Fix the middle word and edit index. Over the suffix bits
the following estimates are uniform.

1. Impose the tests at $S$ above. At any other fixed, finite list
   of odd primes the two coordinates are independent uniform residues
   in the limiting model. At further squarefree $d$ coprime to all
   fixed places, $d\le X^\gamma$, the pair modulo $d$ is jointly
   uniform with the fixed tests, up to $O_R(X^{-\kappa})$ **absolute**
   error per cell. Here $R\ge239$ is a fixed upper bound for the
   fixed primes. The constants $\gamma,\kappa>0$ can be small.
   The same estimate holds omitting all fixed tests while still
   restricting $d$ to primes above $R$.
2. At any single sufficiently large prime $R<\ell\le k^2$, either
   simultaneous zero test $(h,u)$ or $(h,K)$ costs at most
   $\ell^{-2}+O(e^{-cl})$, before conditioning. This is the
   [arbitrary-exterior estimate](chan-pak-realization-at-a-prescribed-answer.md#a-quadratic-test-with-arbitrary-exterior)
   since $g,F$ are units there and $l\gg\log\ell$.

For 1, the guard congruences on $\mathcal F$ for $u$ are built in,
and at $\mathcal P$ the requested $h=u$ is automatic once $q$ is
specified locally. Every other test on $u$ is linear in $q$ with
unit coefficient. Outside $\mathcal P$ the quadratic part of $h$
is the one-apex form multiplied by $g$, a unit. At $7,11,239$ the
quadratic part of $K$ has likewise been multiplied by the unit $F$.
This follows by placing both variable sites in the slot of the
apex. Other terms are at most linear in the free bits.

Here is why simultaneous testing with $K$ costs only a fixed factor.
For a bounded nontrivial combination of the quadratic tests, use
the [mixed switch argument](chan-pak-prescribed-partner-density.md#bounded-levels-and-fixed-primes)
with no dyadic character. The first row alone is tested at three,
and rows one and two at $7,11,239$ are independent. The coefficient
rescalings are units. An active component gives a nonzero mixed
difference and the other primary orders cannot cancel it. Repeating
disjoint switches with a common period gives exponential decay,
uniform in additional linear terms. A pure $q$ character is handled
by the consecutive interval, with error $O_R(d/2^l)$.

If the conductor $a$ on the first quadratic row grows, the only
other quadratic phases have fixed periods away from distance one.
Apply the [fixed-place filter](chan-pak-conditioned-bridge.md)
$(S_0^t-1)(2S_0-1)$, where $S_0$ shifts the site and $t$ is a common
period of those second rows. It kills their tails and the reverse
base of the first row. The jump at base two still has order at least
$a/\gcd(a,3(2^t-1))$. For large $a$ this exceeds $a^{1/3}$.
The same separated test and pivot bound gives exponential decay in
$l$ for $\log a\le c'l$. Linear terms disappear on differencing.
Fourier inversion proves 1 after shrinking $\gamma$. In particular
the fixed $S$ conditions have positive constant probability on each
side. Their cost is independent of $R$.

## 4. Sieve the neighbors of a fixed vertex in both directions

First choose a large fixed $R$. Call a vertex eligible if it satisfies
the tests at $S$ and its first coordinate is a unit at every other
odd prime through $R$. By 3.1 and Mertens' product estimate, at least
$cL/\log R$ vertices on each side are eligible, for $c>0$ independent
of $R$ once $X$ is large enough depending on $R$.

Remove any eligible vertex with a common prime above $R$ in $(h,u)$,
or one in $(h,K)$ up through $k^2$, with the analogous tests on the
right. By 3.2 the discarded number is at most $(C/R+o(1))L$ per
side up to $k^2$. For primes above $k^2$ dividing $u$, fix the middle
word and $q$. There are $O(k/\log k)$ such primes. On the $r+1$
edits, the height step $-2g/65$ is invertible at all of them.
Their union therefore costs
$O((k/\log k)(1/k^2+1/(r+1)))=o(1)$ of all raw choices.
This is an unconditional deletion estimate. Call the survivors good.

For either choice of appendages, good vertices still give primitive
ports. All primes in the table occur in $S$ or equal two, and each
row pair $(g_i,f_i)$ in a single block is coprime. The core first
count and second port coordinate are units on $S$. For the ordinary
slot counts of the extended input, the tests on $K$ at $7,11,239$
also ensure that $g_i h$ and $f_i K$ have no common prime through
$k^2$. The [content criterion](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember)
now gives $G=1$. Indeed $G$ divides both counts and all its prime
factors are at most the order by the singleton cover.

Join two raw vertices by an edge if $N$ in (1) has no prime factor
$\le z=X^\eta$. The following two bounds are the reason the
vertex deletions work. Write $V(R,z)=\prod_{R<\ell\le z}(1-1/\ell)$
over primes. For sufficiently small fixed $\eta>0$,

* each good right vertex has at least
  $c_1 L V(R,z)/(\log R)^2$ **eligible** left neighbors,
* every raw left vertex has at most $C_1 L V(R,z)$ raw right
  neighbors.

The constants $c_1,C_1>0$ may be chosen independent of $R$.
For the lower bound, fix the good right port. At each odd prime
outside $S$ the row $(Ab,2Dv)$ is nonzero. For $\ell\le R$ the
tests $h\ne0$ and $Abh+2Dvu\ne0$ remove at most two lines through
the origin. Their joint survival is at least $(1-1/\ell)^2$.
At $S$ we already have the fixed tests. Above $R$ there is exactly
one excluded line. For the upper bound reverse sides and drop all
small tests. If the row vanishes at even one prime between $R$ and
$z$ the degree is zero. Otherwise the same one-line count applies.

More explicitly, the number divisible by squarefree $d$ supported
on the sieving primes is $L(\lambda/d+O_R(d^2 X^{-\kappa}))$,
by 3.1, for $d\le X^\gamma$. Here $\lambda$ is the fixed-test
model mass, at least $c_2/(\log R)^2$ in the lower bound and one
in the upper. We use the
[fundamental lemma of the combinatorial sieve, C1 and C2](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf).
Take level $X^\rho$ with $0<\rho<\min(\gamma,\kappa/4)$ and
$\eta$ sufficiently small compared with $\rho$. The sum of errors
is $o_R(L/\log X)$. The dimension is one with uniform constants by
Mertens since every local excluded fraction is $1/\ell$.
This proves the two bounds.

Summing the lower bound over good right vertices and subtracting
the upper bound over **discarded eligible** left vertices leaves
at least
$$
 L^2 V(R,z)
   \left(\frac{c_3}{(\log R)^3}-\frac{C_3}{R}-o(1)\right)
                 \gg_R L^2/\log X                                \tag{3}
$$
edges with both ends good. Fix $R$ large enough first, then choose
$\eta$ and let $X$ grow. All the estimates used in the subtraction
are on the same raw libraries. In particular no independence of
the primitivity events and roughness was assumed.

## 5. Projection to the exact center and cost of forgetting the marks

For a fixed good right port the coefficients $(Ab,2Dv)$ are coprime
over the integers by the tests at $S$ and full right primitivity.
At fixed $N$ two distinct left solutions would have $h$ differing
by at least $2Dv>T$. This is impossible in the box. The same
argument reverses the sides. Thus each fiber is a matching of size
at most $L$, with distinct actual right ports and distinct actual
left ports after either scaling. In particular this counts $e=0$
in both lanes simultaneously.

Write $W(N)$ for the number of good edges at the named base $N$
(including the roughness test). An explicit lower bound is
$$
 \#\{X\le N\le 2X: W(N)\ge X^{0.258+\xi}\}
 \ \ge\ \frac{\sum_N W(N)-(X+1)X^{0.258+\xi}}{L}
 \ \gg_R\ \frac{L}{\log X}.
$$
The final inequality follows from (2) and (3). The exponent margin
in (2) absorbs the logarithm.

Given an unmarked host of order $n$, choose the reversed edge and
undo it. In the resulting tournament any cut with all edges going
forward is a prefix of the ordered strong components. There are
at most $n$ choices. The left sink is then unique, and deleting it
and taking the converse on the right recovers the two final rooted
ports since the marked edge identifies the roots. Dividing the
coordinates by the known appendage factors recovers the original
pair. Thus one isomorphism class accounts for at most $n^3$ pairs.
As $n=O(\log X)$, the same exponent margin proves the claim for
nonisomorphic strong tournaments at each target.

**OPEN.** These many common targets have boundedly many prime factors.
The estimate does not select a prime among them. In particular it
does not establish a zero at a prescribed prime. The two simultaneous
coordinates in (1) and the unrestricted algebraic incidence counts
do not supply a bound on the complement of this projection.

**Reproduction.** From the repository root run

    python3 -B 04-computation/experiments/chan_pak_paired_central.py
    python3 -B 04-computation/experiments/chan_pak_primitive_port_growth.py

The first test checks the block profiles, the small example and
local lines including the coincident case. The second certifies
the strict alphabet inequality and the neutral edit step. The
asymptotic argument is analytic.
