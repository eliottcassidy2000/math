# Rooted Fano averages can fail even at a prime and its sevenfold multiple

**PROVED with FINITE-EXACT inputs.** There are physical paired Fano
triples with integral averages in both registers whose exact means
are a prime and seven times that prime, but **neither** mean is
attainable from any tournament on the return plane followed by
three or more short ABBJJ blocks. This holds for four explicit primes
in two swap pairs. The obstruction allows every initial tournament,
every order, every mark and every ternary address.

There is also a positive pair of primes with both sevenfold partners,
by realizing the actual average registers and then doing the same swap.
The obstruction concerns a restricted last stage. It says nothing
against scalar Chan–Pak and leaves other constructions open.

## When a plane is a pair of actual registers

Use the [return edits](torus-return-heights.md). At the root of a
tournament let the registers count Hamilton paths in order as follows.

* $h$ counts the ordinary paths and $e$ those ending at the root.
* $u$ counts paths when every entrance into the root is allowed.
* $g$ counts paths after deleting the root.

MK takes any rooted pair $(h,u)$ to the four registers
$(L,h,L,h)$ with $L=h+2u$. That implication has a converse
**whenever $u$ is odd**, even if the proposed plane board is
allowed to have a completely different order and construction.

**Two prescribed endpoints.** For any distinct $x,y$ in a tournament,
its vertices partition into two directed paths, one ending at $x$
and one starting at $y$, or the same with $x,y$ interchanged.
Take paths $A x$ and $y B$ covering as many vertices as possible.
Every unused vertex loses to all of $A x$ and beats all of $y B$.
Otherwise insertion, using the last predecessor or the first
successor, would enlarge the paths. If there are at least two unused
vertices, split them into two nonempty paths $C,D$. Take $A C y$
and $x D B$. All induced tournaments have a spanning path by
ordinary vertex insertion.

Suppose only $w$ is unused. If $x$ beats all of $B$, use
$A w y$ and $x B$. Otherwise choose $b\in B$ beating $x$.
Let $A_0$ be those vertices of $A$ beating all of $B$.
If $y$ beats some $a\in A_0$, use
$$
             (A\setminus a)\,w\,b\,x,
       \qquad y\,a\,(B\setminus b),
$$
choosing fresh spanning paths on the indicated subsets. Otherwise
use $A_0 y$ and $x w B$. Each leftover vertex of $A$ loses to
some vertex in $B$ and can be inserted after its last predecessor
in the second path. This proves the lemma.

Apply it to any two vertices beaten by a mark. Linking the two
paths through the mark uses a forbidden entrance, so the free
count exceeds the ordinary count. Conversely at outdegree one,
such an entrance would force repetition of the unique beaten vertex
unless the path ends at the mark. Thus on a plane $(L,h,L,h)$
with $L>h$ exactly one vertex $i$ is beaten by the mark. Outdegree
zero gives $L=h$. In the one-win case no path in the deletion $B$
can end at $i$, since the plane requires $e=g$.

Write $B=P\to S\to Q$ with $S$ the strong component containing $i$.
Then $Q$ is nonempty. A strong component has a spanning path ending
at any vertex. For a nonsingleton take a longest directed cycle.
One can insert a mixed outside vertex, or if there are none, strong
connectivity supplies an arc from a vertex beaten by the cycle to
one beating the cycle, allowing two insertions. Thus the cycle spans.

For any tournament $V$ put $H(V)$ equal to its path count and
$$
        F(V)=\sum_{J\subseteq V}H(J)H(V\setminus J),\qquad H(\varnothing)=1 .
$$
Both functions multiply over ordinal sums. The free count at $i$
in $B$ is
$$
             u_B(i)=H(P)u_S(i)F(Q).                              \tag{1}
$$
All prefix vertices come first. Split the suffix into two paths
arbitrarily, one immediately before $i$, one at the end. This is a
bijection, since the only allowed return from $Q$ is into $i$.
Splitting at the new mark in the plane gives $L=h+u_B(i)$.
Indeed, a path with the mark last contributes to $h$ and every
other free path continues from the mark to $i$.

If $|Q|\ge2$, then $4\mid F(Q)$ by pairing complementary subsets
and using oddness of every induced count from the
[odd-cycle formula](chan-pak-disjoint-triangle-cost.md).
Consequently odd $u=(L-h)/2$ forces $|Q|=1$. Remove this terminal
singleton from $B$ and mark $i$. By (1) this gives precisely
$(h,u)$. This proves the converse.

A tempting extension using separated wins fails. On the board with
outmasks $(24,65,3,38,14,23,61)$ append three sinks in succession
and an apex beating vertex zero and the middle sink only. The
registers are $(1125,109,1391,109)$. The free count is exactly the
desired reading for $(109,641)$. The ordinary count falls short
because separated wins permit a forbidden entrance in reverse order.

## A finite obstruction valid at all orders

For $(h,u)=(109,641)$ or $(109,1223377)$ and also for the sevenfold
multiples, the coprimality after dividing by the multiplier forces
$H(P)=1$ in (1). Indeed its only other possible value is 7, excluded
by [THM-1370, spectrum omissions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
Odd $u$ forces $Q$ empty in the rooted board itself. It therefore
suffices to test every mark in every strong component of height $h$.

| $h$ | Strong classes | Marks checked | Hits at either specified free count |
|---:|---:|---:|---:|
| 109 | 26 | 198 | 0 |
| 763 | 283 | 2783 | 0 |

For the larger forbidden pair the size bound alone suffices.
The inventory stops by order 13. Each of the $2^{n-1}$ splits
around a mark contributes at most $h$, since the product of path
counts of disjoint subtournaments is bounded by the full count
by independent odd-cycle packings. Thus $u\le 2^{12}h$ in either
strong component.

The same inventory obstructs an infinite subfamily of the
[original two binary seeds](torus-fano-stopping.md#2-exact-input-and-the-swap).
Use the first paired seed at width $3+3k$, $k\ge0$, and addresses
$0,2,7$. The three pairs are
$$
       (29,496\cdot8^k),\quad (153,470\cdot8^k),\quad (385,405\cdot8^k).
$$
Their average is $(189,457\cdot8^k)$. The Fano offsets after MK
and any short return are $2,4,1$ modulo seven since $8\equiv1$.
The pairs are integral without imposing the additional ternary
height restrictions of the next section. For the average itself
coprimality forces $H(P)=1$. No nontrivial strong component of
height dividing 189 has odd part of $F$ dividing 457. Thus $Q$
consists of singleton components alone. No root of a strong board
of height 189 has odd part of its free count equal to 457. This
excludes the rooted pair for every $k$. The odd converse excludes
the plane at $k=0$.

## Exact prime tests in the address 23 modulo 27

Take three rooted boards with common $h=109$, and three more with
$(7h,7u_i)$. Their outmasks, marks and any terminal sinks are
in the [checker](../04-computation/experiments/torus_register_gaps.py).
The short words below use [the same thirty blocks](torus-fano-stopping.md#2-exact-input-and-the-swap).
Use the first word and, separately, replace the opening BA of the
third block by AB.

| $u_1,u_2,u_3$ | mean $u$ | first word | Physical mean after the edits |
|---|---:|---|---|
| $155,776,992$ | 641 | ABJJB JBBJA BABJJ | impossible by this route |
| $115,65536,3604480$ | 1223377 | ABJBJ BJBJA BAJBJ | impossible by this route |
| $121,148,256$ | 175 | AJJBB JBBJA BAJJB BABJJ | both lanes realized |

In each row all three $u_i$ equal the mean modulo 27. Both
normalized word addresses $b/2$ equal 23 modulo 27.
Define $D=2h+6u$ and $N=h+2u+bD$. Then the three outputs
$N_i=h+2u_i+b(2h+6u_i)$ have exact average $N$ and satisfy
$$
 N_i\equiv N\pmod{54},\qquad
 \{N_i-N\}\bmod7=\{1,2,4\},\qquad
 (h-1)/2\equiv0\pmod{27}.
$$
Here $7\mid b$. The same word realizes every $7N_i$ and
the swap changes $N$ by $42D Q^2$, with $Q=25366448111847648$.
All six mean integers $N$ are prime by the Lucas certificates
in the checker. In row order they are

    24477395541840575631446578649922943350741947429038447
    24477395541840685461782049119979686057374681687468399

    44211573674356496809267918304946835335639088739732976143
    44211573674356695187068340124839088953548403003837280783

    193727119197156063505052757745121863159095703976164103262597546376763
    193727119197156063505052757745156131088568281739931266650960499056187

The last row is a constructive stop. Mark vertex 4 of
$(40,65,3,22,7,30,61)$, and vertex 3 of
$(2,36,9,67,15,157,567,351,127,447)$, starting from zero.
These realize $(109,175)$ and $(763,1225)$ respectively.
MK and either indicated continuation give the two prime heights on
209 vertices and their sevenfold partners on 212 vertices. The
barycentre identity and both realizations persist under arbitrary
further common short returns.

For either of the first two rows, put $n=N$ or $7N$.
Every candidate plane must give some odd $h_0>0$ and integer
$u_0\ge0$ such that
$$
             (1+2b)h_0+(2+6b)u_0=n.
$$
The two coefficients are coprime. For each of the $30^3$ words
choose the least nonnegative $h_0$ by modular inversion and recover
$u_0$. Further choices subtract multiples of $1+2b$ from $u_0$.
In each case there is just one nonnegative solution over the
entire list, exactly the displayed average or its sevenfold copy.
The minimum coefficient of any fourth block times $Q^3$ exceeds all
these targets. No longer word can help. The odd converse and
inventory now exclude every possible initial plane for these four
primes and their partners.

## Failure at growing precision

For each $j\ge5$ the second row extends to infinitely many
counterexamples to automatic rooted and plane realization even
with any prescribed normalized ternary word address extending
23 and any desired residue of $N$ modulo 1597. Primality is not
asserted in this extension.

Choose $\lambda=5^a$ with $109\lambda\equiv1\pmod{3^j}$.
The exponent $a$ is even. Replace 65536 and 3604480 by
$256\cdot2^s$ and $110\cdot2^t$ with both equal to 115 modulo
$3^{j+1}$, and $s,t$ congruent to 8 and 15 respectively modulo
1596. Indeed 2 and 5 generate the units modulo each power of
three. Their squares are 1 modulo 3 but not modulo 9 and cubing
raises that valuation by one. The required exponent classes
modulo $2\cdot3^j$ already agree with 8 and 15 modulo 18 by the
original mod-27 table. Compatibility with 1596 only requires
agreement modulo six. Take both exponents positive and arbitrarily
large by the Chinese remainder theorem.

These changes append different numbers of sinks to the original
boards. Multiply all register pairs by $\lambda$ by putting $a$
four-vertex, five-path boards before them in ordinal sum. The Fano
offsets persist since $\lambda$ is a nonzero square modulo seven.
The three free counts now agree with their mean modulo $3^j$.
The new mean scale $D$ is $668\lambda\bmod1597$, hence a unit.
The [five-block table](torus-fano-stopping.md) realizes the required
two address conditions using one common word.

Nevertheless the averaged free count is odd and arbitrarily large
at the fixed ordinary height $109\lambda$, and likewise in the
sevenfold copy. By (1) an odd free count forces the suffix empty.
Every vertex of its strong root component of size at least three
belongs to a directed triangle, since some out-neighbor must beat
an in-neighbor. Thus with ordinary count $h$ that component has
order at most $3(h-1)/2$ by counting triangles in the packing
expansion. The singleton case is immediate. This bounds the free
count in terms of $h$ alone. The odd converse excludes both planes.
This extension concerns the specified averaged pairs only, leaving
other lines at the same scalar unrestricted.

## Reproduction

Run `python3 -B 04-computation/experiments/torus_register_gaps.py`
with a C++17 compiler. The [inventory](../04-computation/experiments/torus_register_gaps.cpp)
starts with a triangle, tries every nonconstant one-vertex insertion
and discards heights above 763. Completeness follows from strong
deletion and monotone insertion as in
[THM-4744, strong inventories](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).
For all masks at once use the path split counts with prescribed
endpoints on complementary subsets. A new win adds the starting
count and loses the ending count at that vertex. At an internal
split the predecessor must beat the new vertex and the
new vertex must beat the successor. Update this cut sum one bit at a
time. Canonicalization refines by out-neighbor color counts and
tries every order inside residual ties. The layer after 13 is empty.
A separate Python path calculation verifies the retained heights
and computes $F$ and every free count using all subset splits.
The [output](../04-computation/experiments/torus_register_gaps.txt)
includes the actual board sizes, the prime checks and the hostile
two-win control.
