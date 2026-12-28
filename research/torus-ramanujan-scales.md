# The 42-fold divisor record and simultaneous root residues

**PROVED with FINITE-EXACT inputs.** In the 30-block alphabet of
[simultaneous lifts](torus-swap-lift.md), 172 free blocks suffice
to prescribe the entire mobile residue of the moving root modulo
$293318625600$ and $1597^2$ simultaneously. The prefix can have
any ternary address extending $23\bmod27$. The free blocks change
higher ternary digits. With the *whole* address prescribed the same
support holds for sufficiently long words by the earlier lift theorem.
This still leaves the integer quotient and physical right partner open.

## Two divisor records

Use $\tau$ for divisor count and $I(n)=\sigma(n)/n$ for abundance.
[Highly composite](https://mathworld.wolfram.com/HighlyCompositeNumber.html)
and [superabundant](https://mathworld.wolfram.com/SuperabundantNumber.html)
ranks start with 1. [Superior highly composite](https://mathworld.wolfram.com/SuperiorHighlyCompositeNumber.html)
ranks $S_i$ start with 2. Here $M=S_{15}=6983776800$ and
$N=293318625600=42M=21S_{16}$.

| number | superior rank | divisor record rank | abundance record rank | $\tau$ |
|---|---:|---:|---:|---:|
| 5040 | 8 | 19 | 19 | 60 |
| 55440 | 9 | 28 | 24 | 120 |
| $M$ | 15 | 76 | 55 | 2304 |
| $2M$ | 16 | 78 | 56 | 2688 |
| $7M$ | — | 82 | 60 | 3456 |
| $21M$ | — | 88 | — | 4320 |
| $23M$ | — | 89 | 62 | 4608 |
| $N$ | — | 91 | — | 5040 |
| $46M$ | 17 | 92 | 63 | 5376 |

The [earlier divisor box](../05-knowledge/results/micro_macro_descent_atlas_20261205/SEVENFOLD-SQUARE-RIGIDITY-AND-THE-19TH-RECORD.md)
and [1596 identity](../05-knowledge/results/moore_1596_hexagon_duality_20261205/README.md)
meet at
$$
 P=1597=1+3\cdot19\cdot28
       =1+19\frac{5040}{\tau(5040)}.
$$
The consecutive superior records have ordinary ranks the prime 19
and the perfect number 28. The common initial list of ordinary divisor
and abundance records ends at rank 19.

**Correction to the proposed abundance interpretation.** $N$ is the
least number with at least 5040 divisors. It fails superabundance.
The exponents in $M$ at $2,3,5,7,11,13,17,19$ are
$(5,3,2,1,1,1,1,1)$. Raising those at $2,3,7$ by one gives
$$
 \frac{\tau(N)}{\tau(M)}=\frac{35}{16}>2,\qquad
 \frac{I(N)}{I(M)}
 =\frac{127}{126}\frac{121}{120}\frac{57}{56}
 =1+\frac{9733}{282240}.
$$
For a new prime $q>19$, adjoining $q$ doubles $\tau$ and multiplies
$I$ by $1+1/q$. Thus $23M<N$ beats $N$ in abundance. The first new
prime where $N$ wins is 29, by the narrow ratio
$I(N)/I(29M)=1+17/8467200$.

The [sporadic group orders](https://encyclopediaofmath.org/wiki/Sporadic_simple_group)
give $29,41,59,71$ as the Ogg primes absent from the Baby Monster.
Here 29 is exactly the crossover above and $41^2$ divides the return
scale $Q$ below. These comparisons use prime supports. For the
[earlier six labels](../05-knowledge/results/monster_baby_zsigmondy_leech_13_seam_20261209.md)
the order ratio $U=|\mathbb M|/|\mathbb B|$ instead uses exponents.
The map $d\mapsto\max\{j:d^j\mid U\}$ has
$4\to2\to5\to3\to7\to4$ and $13\to2$. Its displayed labels
form $1+\{d:d\mid12\}$. This map depends on the normalization
of $U$. No action of either sporadic group on a tournament follows.

**Rank certificate.** Both record tests reduce to nonincreasing
exponents on consecutive primes, with 1 represented by the empty list.
Interchanging $j<k$ on $p<q$ shrinks the number, preserves $\tau$
and strictly increases $I$. The gain on those factors is the sum of
$p^{-i}q^{-r}-p^{-r}q^{-i}>0$ over $j<i\le k$, $0\le r\le j$.
This includes a skipped prime when $j=0$. The replay enumerates all
3609 such lists through $46M$ and compares exact ratios. For the
superior ranks it gives rational $\epsilon=r/10000$ making each listed
successor through $S_{17}$ a strict maximizer of $\tau(n)n^{-\epsilon}$.
For exponent $k$ the last multiplier $(k+1)/(k p^\epsilon)$ must
exceed 1 when $k>0$, and the next must be less than 1. Check up to
the first absent prime by integer powers. Each optimal exponent is
nondecreasing as $\epsilon$ falls. Adjacent verified maxima differ
by a single prime, leaving no room for an intermediate maximum.
This finite proof needs no global assertion on consecutive superior records.

## What the $4+5+6$ split keeps

Mark cyclic positions in components of sizes $4,5,6$. Then
$4\cdot5\cdot6=120=5!=T_{15}=\tau(55440)$ and
$\operatorname{lcm}(4,5,6)=60=\tau(5040)$. A bijection of marked
positions to divisors of $55440$ is
$$
 (a,b,c)\longmapsto
 2^b 3^{c\bmod3}5^{c\bmod2}7^{a\bmod2}11^{\lfloor a/2\rfloor}.
$$
Use least nonnegative representatives. CRT recovers $c$, two bits
recover $a$, and removing the 11 factor pairs $a$ with $a+2$.
This gives precisely the divisor set of $5040$. The simultaneous
unit shift has two orbits distinguished by $a-c\bmod2$, each of
length 60 upstairs and 30 downstairs. The high bit of $a$ needs
a carry, so the bijection is not an isomorphism of additive exponent
groups. Replacing a four-vertex path by a star retains this marked
count but does not supply the cyclic marking or preserve adjacency.

## Which root residues can move

Use the [letter rules](torus-fano-stopping.md) and the
[moving mark](torus-vector-fano.md#5-expose-a-new-root-after-the-swap).
For the 30 permutations of ABBJJ, set
$$
 Q=25366448111847648,\quad
 x=\sum_{i<j}Q^i d_i,\quad d_i=b_i/2,\quad y=x/7.
$$
These are return coefficients. No enumeration of paths at metagraph
nodes is needed. For fixed input registers $h,v$ let
$g=h+3v$, $D=2g$, $L=h+2v$. The moving root depends on a single
coordinate
$$
 H=L+28g y,\qquad (a,c)=(Q^j D-H,2H).
$$
The coordinate $a$ remembers $H$ at every modulus. With a fixed
right pair $(b_R,V)$ the join is
$Q^j D b_R+(4V-b_R)H$. All claims about the support below transfer
by these affine maps, including possible collapses for nonunits.

Factor
$$
 N=28\cdot208\cdot81\cdot R,\qquad
 R=621775=5^2\cdot7\cdot11\cdot17\cdot19.
$$
Here $208\mid Q$, $v_3(Q)=1$, and $\gcd(Q,RP)=1$.
Prescribe $x\bmod3^k$ with $k\ge4$ extending $23\bmod27$.
Then $y\bmod81$ is fixed, and $y\bmod208$ equals the first
digit $d_0/7$ modulo 208. The ten choices with $d_0\equiv2\bmod3$
give the ten distinct residues
$$
 25,28,54,77,80,106,158,181,184,195.
$$
Every such first block can be extended to the prescribed prefix since
there are ten choices per next ternary digit and $v_3(Q)=1$.

**Exact support.** At any length $j\ge k+172$, all $y\bmod RP^2$
occur for each of these ten residues. Thus if $g$ is a unit modulo
$NP$, the moving root has exactly $10R=6217750$ classes modulo $N$
and $10RP^2=15857805559750$ classes modulo $NP^2$.
For arbitrary $g$ the image of the same CRT list under the displayed
maps is exact. With $j=k$ sufficiently large the support conclusion
also holds. Fix the first block and apply the earlier
[full-address theorem](torus-swap-lift.md) with modulus $RP^2$
to the remaining $j-1$ blocks, dividing the residual ternary target
by $Q$ after removing a factor of three.

**Explicit proof for a free suffix.** Keep any $k$-block prefix.
A switch BABJJ to ABBJJ at suffix position $s$ adds $3Q^{k+s}$ to
$y$, a unit times $Q^s$ modulo $RP^2$. Each row of the table gives
binary choices. For one choice at index $i$ switch all sites
$u+i+t$ with $t$ in the indicated set, or none.

| quantity controlled in order | $u$ | range of $i$ | offsets $t$ |
|---|---:|---:|---|
| residue modulo $P$ | 73 | 0 to 12 | 0 |
| next digit modulo $P^2$ | 0 | 0 to 12 | 0, 20, 37 |
| residue modulo $R$ | 50 | 0 to 22 | 0, 47, 73, 99 |

The 144 sites are disjoint in $0,\ldots,171$. Other sites can be
fixed arbitrarily before choosing switches. The decisive identities are
$$
 1+Q^{20}+Q^{37}\equiv463P\pmod{P^2},\qquad
 B=1+Q^{47}+Q^{73}+Q^{99}\equiv0\pmod{P^2},
 \quad B\equiv19093\pmod R,\quad (B,R)=1 .
$$
For the powers $1,Q,\ldots,Q^{t-1}$ the subset sums cover $P$
at $t=13$ and $R$ at $t=23$. The preceding lengths give only 1581
and 621139 classes, respectively. The replay verifies these facts by
taking the union of the current set with its translate by $Q^i$ at
each step. Thus each row can meet its prescribed residue without
disturbing earlier rows. In particular one can prescribe the same
word for a synchronized sevenfold pair. Both anchors move together.
The switches transport any existing coordinatewise barycentric equality
by linearity, while the numerical center can change. Congruences
alone give no bound forcing the common quotient to zero.

Replay with `python3 04-computation/experiments/torus_ramanujan_scales.py`
from the repository root.
