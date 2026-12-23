# A square-sum test for the extra five and Hamiltonian counts of every jump size

**PROVED.** On the \(7\cdot 3^j\) ladder the binary affine chain
invariant jumps by one at even rungs, including the increase
from eight to nine at dimensions 31 and 32. It stays unchanged
at odd rungs. The even rungs are exactly those on which a three-edge
square-sum path can use equal outer sums. The first jump
already occurs at \(3,4\), although seven is a Hamiltonian hole.

There is also a converse test on actual tournament counts. With
equal outer sums and every vertex confined below or at the larger
endpoint, **every positive jump size** occurs infinitely often.
One seven-vertex tournament followed by pairs of triangles suffices.
Thus the five-adic multiplicity itself cannot obstruct attainment,
even at an arbitrarily prescribed positive value.

## Which dimension belongs to a count?

For an odd integer \(h=2a+1\) set \(b=a+1\). Write \(c(d)\)
for the maximum transitive \(A_5\)-chain length at a point of
the full binary affine group in dimension \(d\). By
[Theorem 1 on binary five-frames](quillen-five-frames-and-binary-matrix-ranks.md),
\[
 c(d)=\sum_{r\ge0}\left\lfloor\frac{d}{4\cdot5^r}\right\rfloor,\qquad
 \Delta(h)=c(b)-c(a)=v_5(|K_h(\mathbf F_2)|)
 =\begin{cases}
 1+v_5(h+1)& h\equiv7\pmod8,\\
 0&\text{otherwise}.
 \end{cases}
\]
Indeed the finite-field group has order \(2^b-1\), and
\(v_5(16^s-1)=1+v_5(s)\). The calculation uses the finite-field
formula alone. The alternating sections live in the affine group,
not in the cyclic \(K\)-group or the tournament stabilizer.

For \(h=7\cdot3^j\), one has \(h\equiv7\pmod8\) exactly when
\(j\) is even. In that case \(h\equiv\pm2\pmod5\), so
\(\Delta(h)=1\). The first three values of \((c(a),c(b))\) are
\((0,1),(2,2),(8,9)\).

A path \(a,u,v,b\) with sums \(R^2,S^2,R^2\) forces
\(2R^2-S^2=h\). Modulo three this form vanishes only if both
arguments vanish, so the three-adic valuation must be even.
Conversely at even \(j\ge2\) put \(q=3^j\), \(R=2\sqrt q\),
\(S=\sqrt q\). Then \(u=(q+1)/2,\ v=(q-1)/2\).
At \(j=0\) use \(3,13,12,4\). The path at \(j=2\) is
\(31,5,4,32\), with sums \(36,9,36\).
These paths are shortest since \(v_7(h)=1\) rules out an edge
and consecutive positive squares cannot differ by one.
The [square-sum cutoff](collatz-chan-pak-zsigmondy-square-sum-ladder-cutoff.md)
also allows unequal outer sums, for which the parity test fails.

The signed updates \(a'=3a+1,\ b'=3b-1\) preserve the address
pair. They omit the parity check and halving of an actual
Collatz shortcut. The [Zsigmondy calculation](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md)
explains a different distinction. Among these \(h\) the only
Mersenne numbers are 7 and 63. The returning prime 5 at
\(K_{63}\) divides \(2^{32}-1\), not 63. The tournament boundary
is different again. [THM-1370 on the two holes](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
excludes 7 and 21, while all subsequent rungs are attained.

## Three families with the same square-sum constraint

Start with the transitive chain in increasing order and add one
apex that beats exactly the positions marked 1, reading from
left to right. Append \(2k\) directed triangles as separate
components with all edges between components pointing forward.
Write \(q=9^k\).

| Apex word | Base count \(m\) | Roots \(R,S\) before scaling | \(u,v\) after scaling |
|---|---:|---|---|
| 11000 | 23 | 4, 3 | \((9q+1)/2,(9q-1)/2\) |
| 101010 | 31 | 4, 1 | \((q+1)/2,(q-1)/2\) |
| 1001100 | 63 | 6, 3 | \((9q+1)/2,(9q-1)/2\) |

The [one-apex formula](chan-pak-one-apex-all-modulus-buffered-bit-compiler.md)
gives \(m=1+2\sum_{i<j}w_i(1-w_j)2^{\max(0,j-i-2)}\).
All directed cycles meet the apex. In the odd-cycle packing
polynomial each base therefore contributes \(1+(m-1)t/2\).
Every triangle contributes \(1+t\). In particular the ordinary
Hamiltonian count is exactly \(h=mq\). The base can be checked
independently just by listing directed Hamiltonian paths.

Scale both roots by \(3^k\). Each row gives the displayed
intermediate vertices for the endpoints of \(h\), since the
outer sum is \(R^2 q\) and the middle sum \(S^2 q\).
All four vertices are distinct positive integers at most \(b\)
except for \(m=31,k=0\), where the formula gives \(v=0\).
In that case \(15,85,84,16\) works without confinement. Indeed
no confined symmetric bridge works there. The two possible
outer sums 16 and 25 give a zero vertex or the nonsquare
middle sum 19, respectively.
These paths are shortest by the nonsquare and consecutive-square tests.

For all three families \(h\equiv7\pmod8\). At \(m=23,63\)
the jump is always one, because \(m9^k\equiv\pm2\pmod5\).
For \(m=31\) and each \(r\ge1\) the condition
\[
                   \Delta(31\cdot9^k)\ge r+1
       \iff        31\cdot9^k\equiv-1\pmod{5^r}
\]
selects **one class modulo \(2\cdot5^{r-1}\)**. Indeed
\(v_5(81-1)=1\), and raising an element of \(1+5\mathbf Z\)
to the fifth power increases the valuation of its difference
from one by exactly one. Thus 9 has order \(2\cdot5^{r-1}\)
and generates all units congruent to \(\pm1\bmod5\).
The target \(-1/31\) belongs to this subgroup. Passing to the
next level keeps exactly one of the five refinements.
Consequently exact jump one has density \(1/2\) among the
indices \(k\), and exact jump \(s\ge2\) has density
\(2/5^{s-1}\). For instance \(k=1,3\) give \(279,22599\)
with jumps two and three.

The consecutive powers \(8=2^3,\ 9=3^2\) have distinct jobs
here. Two triangles multiply the number of paths by nine, keeping
the low three bits and scaling the square sums by a square.
No uniqueness theorem for consecutive perfect powers is needed.

## The two coefficients the ordinary spectrum reads

Let \(I_T(t)=\sum_r\alpha_r t^r\), counting packings of \(r\)
vertex-disjoint directed odd cycles of length at least three,
including the empty packing. The
[Grinberg–Stanley formula](https://arxiv.org/abs/2307.05569)
gives \(H(T)=I_T(2)\). Consider the normalized series
\[
 J_T(z)=e^{-z}\sum_{n\ge2}\frac{z^{n-2}}{(n-2)!}I_T(n-2)
       =\sum_j B_j(T) z^j .
\]
It is an integer polynomial. Each packing of size \(r\) admits
\(u^r\) functions to \(u\) colors. Partition the cycles by
nonempty color fibers, then inject the \(j\) groups into the
colors. Thus \(B_j=\sum_r {r\brace j}\alpha_r\), with Stirling
numbers of the second kind. The normalized exponential series
takes the falling factorial \((u)_j\) to \(z^j\).
The change of coefficients is triangular with diagonal one.
In particular
\[
             H(T)=1+2(B_1+B_2),\qquad
             I_T(3)=1+3B_1+6B_2+6B_3 .
\]
Thus the lower endpoint \(a\) equals \(B_1+B_2\).
The excess over \(3a+1\) in the ternary count is exactly
\(3B_2+6B_3\). It vanishes precisely when no two odd cycles
are disjoint. For the 63 seed the ternary count is 94 and
appending a pair of triangles takes it to \(94\cdot16\), while
the new ordinary count 567 gives \(a=283\) and \(3a+1=850\).

For the ordinal sum \(T\oplus U\), the full multiplication rule is
\[
 J_{T\oplus U}(z)
     =\sum_{i\ge0}\frac{z^i}{i!}J_T^{(i)}(z)J_U^{(i)}(z).
\]
The cycles stay inside their own components. Partition each side,
select \(i\) blocks on each, and match them bijectively to create
the blocks that meet both sides. This gives exactly
\(\binom ji\binom li i!\) matchings for \(j,l\) input blocks
and \(j+l-i\) output blocks. The declared first two positive
coefficients close under this operation because the output block
count is at least \(\max(j,l)\).

Setting \(z=\pi\) makes the series weights exactly
\(\pi^{n-2}/(n-2)!\), with total before normalization \(e^\pi\).
The exact value \(J_T(\pi)\) determines the polynomial by
[transcendence of \(\pi\)](https://mathworld.wolfram.com/Pi.html).
Finite precision is a separate question. This needs no
[Schanuel assumption on logarithmic marks](schanuel_chan_pak_reciprocal_clock_gluing_20261212.md).
The strict bounds \(22<\pi^e<23<e^\pi<24\) explain the selection
of the 23 seed. They follow by raising the rational enclosures
\(3.14<\pi<3.15,\ 2.718<e<2.719\) to rational powers and clearing
denominators. They do not force tournament realizability.

The polynomial counts disjointness and grouping. It forgets
cycle lengths, the vertex labels and their internal geometry.
For example a transitive component can be appended without changing
it. A [rooted Moore neighborhood](../05-knowledge/results/rooted_moore_simplex_berggren_zsigmondy_27_20261208.md)
in degree two gives a triangle of projected points, and degree
three gives a tetrahedron. Their simplex numbers count lattice
points by total weight. The colorings above count
functions from a specific packing. Replacing these by weak
compositions would already give three color histograms instead
of four functions at two cycles and two colors.

## The marked multiplication wedge

In the [counting version of the four operations](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md)
the essential choices are how to combine local counts and
which quotient and remainder to keep. For lower endpoints
\(a,c\) an ordinal join gives \(a+c+2ac\), since the ordinary
counts multiply. This is associative. It never supplies a
free operation of addition on Hamiltonian counts.

The [signed table comparison](collatz-signed-modular-table-wedge-carry-law.md)
uses adjacent odd moduli \(4b-1,4b+1\). At \(b=(h+1)/2\)
they become \(2h+1,2h+3\). The centered triangular region
\(1\le x\le y\le h\) is asymptotically one eighth of the
first table. On its boundary put \(y=h\), \(x=2c+1\le h\).
The product of the two Hamiltonian counts, whenever realized,
has the two expansions
\[
 xh=c(2h+1)+(h-c)=c(2h+3)+(h-3c).
\]
The quotient drops by exactly one on the second table iff
\(3c>h\). For \(3c=h\) the new remainder is zero.
The wrap fraction on this odd boundary tends to \(1/3\),
while the full centered region gives \(1/8\) in the cited
calculation. On the triangle-pair update \(x=9\) the remainders
are \(h-4,h-12\) for every seed above and all descendants.
This is an integer identity in the table. It imposes no Collatz
trajectory.

**OPEN.** To prove [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
one still needs all \(B_1+B_2\) outside \(3,10\), with real
tournament packings. In particular a prime target requires one
nontrivial strong component. Repeated triangle joins alone
cannot supply such targets.

**Replay.** The [checker](../04-computation/experiments/chan_pak_five_adic_square_ladder.py)
enumerates all paths at the three bases, checks the square paths
and jumps, tests the phase classes through \(5^6\), and compares
the polynomial multiplication with the direct Stirling transform.

    python3 -B 04-computation/experiments/chan_pak_five_adic_square_ladder.py
    python3 -OB 04-computation/experiments/chan_pak_five_adic_square_ladder.py
