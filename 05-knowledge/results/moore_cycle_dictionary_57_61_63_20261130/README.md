# The cycle dictionary, the 57–61–63 edit, and the square-root cutoff

**PROVED:** the cycle transfer and marked parity law; a common-flank
Moore detour dial, conditional on degree-57 existence; the closure
bound. **FINITE-EXACT:** the actual eight-vertex arc square, checked
by subset DP and odd-cycle enumeration, and the small marked
triangle completion minima. **CITED:** the Moore restrictions,
the inherited classification of height 63, and Schoenfeld's bound.
There is no implication between the two open existence problems.

## 1. Degree two supplies the dictionary, not another open degree

A connected simple 2-regular graph is a cycle. At diameter $D$,
the Moore bound is $1+2D$; equality gives precisely $C_{2D+1}$.
At diameter two this is just $C_5$. The degrees $2,3,7,57$
in [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf)
are all for the **fixed diameter two**. Do not treat every odd
cycle as a diameter-two example.

In the [marked gluing language](../tournament_marked_gluing_language_20261129/README.md),
place a local choice at each vertex of a **conflict cycle**:
adjacent choices cannot coexist. This cycle is at the level
of conflicts; it is not the directed support of any one mark.
The independent-set packing polynomial of a cycle has the
two-state transfer
$$
Z_{C_m}(z)=\operatorname{tr}\left(
\begin{pmatrix}1&z\\1&0\end{pmatrix}^m
\right)
=\lambda_+^m+\lambda_-^m,\qquad
\lambda_\pm=(1\pm\sqrt{1+4z})/2 .
$$
The state records whether the last choice is occupied and forbids
two consecutive occupations. The trace closes the ring. At $z=2$
this is exactly $2^m+(-1)^m$, in particular $2^{2D+1}-1$ for
a degree-two Moore conflict ring. This is a marked packing
number, not the Hamilton height of the same ring completed to
a tournament.

There is a literal algebraic bridge. At weight $z=d-1$, the
**negative** of this transfer matrix has characteristic
polynomial $X^2+X-(d-1)$, the polynomial of the two nonconstant
Moore adjacency modes. At $d=3,7,57$ these modes are
$(1,-2),(2,-3),(7,-8)$. In the conflict-cycle trace each mode
occurs once; in a Moore adjacency matrix their multiplicities
are a separate integral constraint. This explains the common
quadratic, not equality of graph counts.

For a conflict triangle $Z(2)=7$. An extra independent mark
multiplies this by 3 to give 21. The ordinary Hamilton
readout does *not* thus manufacture the two forbidden values.
For three prescribed directed triangles each meeting each
other in one vertex, a sharp bounded test makes the leakage
visible. If they share the same site, the ordinary completion
minimum on their seven sites is 31 (4096 completions). If the
three contacts are distinct and form a directed triangle,
the minimum on the six sites is 29 (64 completions). These
are two specified orientations of supports, not a general
classification of every way to encode a conflict triangle.
They are checked by direct enumeration. Adding a disjoint
directed-triangle support multiplies these ordinary lower
bounds by at least 3: the ordinary odd-cycle expansion on
the union contains at least all disjoint unions of packs
from the two supports. The marked readout would say 21
while these physical models force at least 93 and 87.
An ordered join attains each product on these supports.

## 2. The marked ring gives 57 and 61, but the exit to 63 changes the alphabet

At six choices the conflict hexagon has $Z(2)=65$.
Forbidding an opposite pair removes exactly one independent
set of size two, whose weight is four: the neighbors of
the opposite pair leave nowhere to attach more choices.
The three opposite pairs are mutually exclusive events,
so adding their conflicts one at a time gives
$$
65,\quad61,\quad57,\quad53 .
$$
It cannot give 63: for any conflict graph on $m$ enabled
marks, $Z(2)\equiv1+2m\bmod4$. Altering incompatibilities
alone cannot affect this residue. Crossing from 61 to 63
means altering an odd number of enabled primitive choices
modulo two. The next section tests that principle on
an actual tournament, without marks suppressing other cycles.

## 3. A genuine ordinary tournament 57–61–63 path

Use the inherited minimal eight-vertex height-63 core
with outgoing masks $(102,252,248,241,225,192,128,1)$.
The [complete classification and unique 61 exit](../moore_chanpak_gap63_core_exit_20261129/README.md)
cover all height-63 tournaments, including singleton padding.
On the chosen representative let $e=\{0,4\}$ and $f=\{5,7\}$.
The four entries of the actual arc square are:

| Reversals | Ordinary $H$ | Counts of odd cycles of lengths 3, 5, 7 | Disjoint pairs of lengths (3,3), (3,5) |
|---|---:|---|---|
| none | 63 | 8, 17, 6 | 0, 0 |
| $e$ | 61 | 7, 17, 6 | 0, 0 |
| $f$ | 71 | 8, 12, 5 | 4, 1 |
| $e,f$ | 57 | 7, 12, 5 | 2, 0 |

The [ordinary odd-cycle expansion](https://arxiv.org/abs/2307.05569)
gives $H=1+2c+4p$ here, since three odd cycles cannot fit on
eight sites. Before the interior arc $f$ is touched, deleting
the apex 0 leaves all arrows forward. So every odd cycle
contains that mark. The move $e$ destroys two triangles and
creates one, exchanges one pentagon for another, and leaves
all heptagons alone. Its total shift is exactly $-2$.
The move $f$ makes an internal triangle, so bilinear packing
terms now matter: the interaction in the arc square is
$57-61-71+63=-12$, entirely from destroying three potential
pair contributions when both moves are made. In other words
the coarse cycles do not just sum independently.

From the **same** 61 witness there is also a reversal of
$\{0,3\}$ to count 65. Thus it has exits to both 57 and 65
at displacement four, while 63 connects to 61 but not to
65 by an absolute-unit reversal. There is no 63-to-57
single edit: all 28 internal reversals miss 57, and an
external edit in a padded host retains the induced 63-core,
so its whole height is at least 63 by path insertion.
Together with the two-edit square, the distance from
the height-63 fiber to the height-57 fiber is exactly two
in the ordinary arc-reversal metagraph. The second two-edit
pair at order eight is also listed in the replay; the route
through 61 is not claimed to be the only two-edit path.

## 4. Conditional Moore version: four cycle lengths on one common 57-site support

The inherited [heptagon-to-21-to-63 detours](../moore_57_heptagon_63_detours_20261127/README.md)
already give the individual lengths 57, 61, 63 and 65
through a common original 21-cycle. The stronger statement
here keeps the **same twelve long detours**, not just the
same original cycle.

In the canonical 21-cycle, start with the fourteen edges
designated to stretch to four edges for the 63-cycle.
Reserve two of these as switches, say the first two
edges of a single three-edge piece. Keep the other
twelve four-edge detours fixed across all four outputs.
Put the two reserved edges through variants of lengths
$(1,1),(1,5),(4,4),(5,5)$, respectively. Outside this
two-edge pocket everything is identical, so the lengths
are $57,61,63,65$. The 63-cycle retains the seven
nine-edge pieces.

To make this simultaneous, first choose the two five-edge
alternatives with disjoint internal vertices outside the
21-cycle, using the inherited detour grid at its first two
stages. Next choose the two reserved four-edge routes
and the twelve common four-edge routes, avoiding both
five-edge alternatives and all preceding internal sites.
With $j$ four-edge routes already chosen, each endpoint
has at most $4+4+j$ blocked side neighbors. The first 4
bounds original scaffold neighbors besides its partner.
Each five-edge route has four internal consecutive sites,
of which an outside vertex can neighbor at most two,
since two contacts at distance one or two would give a
triangle or square. Each four-edge route has at most
one such blocked side neighbor by the same argument.
There are at least $(48-j)^2-(27+3j)$ choices in the remaining
rectangle of the inherited edge grid, allowing for forbidden
middle sites. For $0\le j\le13$ this is at least 1159.
All the variants are therefore made with disjoint interiors
when required. Their common 57 sites are the original
21 and the 36 new sites on the twelve shared detours.

**Closure strengthens the shared-support result.** In a
hypothetical degree-57 graph, any vertex set with at least
51 sites containing a cycle generates the graph under
adjoining unique common neighbors of nonadjacent pairs.
The inherited [spectral cut and closed-set proof](../moore_57_63_cycle_spanning_scaffold_20261127/README.md)
forces any proper closed set to have at most 65 sites,
and says its induced graph is a star or a regular
diameter-two Moore graph (apart from the empty/singleton
case). A star cannot contain the seed cycle. The only
positive possibilities for regular degree in that size
range from Hoffman–Singleton are 2, 3, and 7, of orders
5, 10 and 50, respectively. In particular all four dial
settings have a **single common spanning seed**, already
the 57-cycle at the first setting. Arbitrary 57-site sets
need not span: a degree-57 star has 58 sites and is closed.
This is a conditional assertion about available local
routes, not a construction of the Moore graph and not
a transfer of graph length to tournament height.

## 5. Why logarithms give 8, and where the square root actually enters

For the prime-counting note, start with the
[Riemann–von Mangoldt zero count and Schoenfeld, §6](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf).
For positive zero ordinates,
$N(T)=(T/2\pi)\log(T/2\pi)-T/(2\pi)+O(\log T)$.
Weighting each ordinate by its reciprocal and using
partial summation gives leading term
$(\log T)^2/(4\pi)$. Include the conjugate half and
the leading term is $(\log T)^2/(2\pi)$.

There are **two different appearances of square-root scale**:
1. On RH, each explicit-formula mode $x^\rho$ has
   absolute value $\sqrt x$, since $\Re\rho=1/2$.
2. Schoenfeld's smoothed zero cutoff is on the
   square-root scale up to logarithms, so
   $\log T=\tfrac12\log x+O(\log\log x)$.
   That halves the logarithm, and **squaring gives a
   factor of one quarter**. Thus $(2\pi)^{-1}\cdot1/4$
   gives $(8\pi)^{-1}$ in the leading envelope for $\psi$.

Partial summation from weighted primes to their count
divides the leading contribution by $\log x$, leaving
$\sqrt x\log x/(8\pi)$ for $\pi-\operatorname{li}$.
The cutoff calculation explains the coefficient;
Schoenfeld's explicit smoothing, error terms and finite
checks are what prove the inequality for $x\ge2657$.
The theorem is an upper bound, not a statement that the
error attains that scale. The
[shorter Lean replay](https://math.mit.edu/~drew/shortgrh/)
independently checks RH and the companion $\psi$ estimate.
Neither square root is a consequence of having eight
vertices in the tournament core: the true common idea
is retaining the modes before taking an aggregate bound.

Run python3 replay.py for all small completion checks,
cycle and arc inventories, and the common-flank
detour arithmetic.
