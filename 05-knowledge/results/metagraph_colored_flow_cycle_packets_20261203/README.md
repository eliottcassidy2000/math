# Abstract two-color lifts, Hamiltonian packets, and a size-five counterfeit

Use the fixed Hamiltonian path, free-tile complement phi as the
matching, and path-reversal reflection tau. Blue means tau-fixed;
black means nonfixed. We distinguish the unmerged graph on
ordinary isomorphism classes from the converse-merged graph.
A loop counts twice in all degree statements.
[Royle et al.](https://arxiv.org/abs/2204.01947) concerns
equinumerosity with even graphs, not this two-color incidence
characterization. Prior work:
[open/closed tilings](../../../01-canon/theorems/THM-4729-closed-and-open-tilings-hamiltonian-cycle-bipartition-of-the-metagraph-lines-and-the-forced-arrangement.md)
and [port rigidity](../metagraph_port_rigidity_20261023/PROOF.md).

## Count, involution, and the abstract lift

For n>=3 write m=binomial(n-1,2), f=floor((n-1)/2),
Omega=(m+f)/2. There are 2^(m-1) lines and
2^(Omega-1) blue lines. A class has H/|Aut| tilings:
automorphisms act freely on paths and have odd order, and
Redei gives H odd. Hence all ordinary class degrees are odd,
and their count is even by handshaking. This does not extend
to merged nodes: a converse pair has twice an odd count and
no blue incidence. At a self-converse vertex, blue incidence
is odd by reduction modulo 2 under the reflection on its odd
fiber, and black incidence is even.

Every line joins a closed and an open tiling (the closing
chord toggles). Reflection preserves the closing mark and
the color. Reflection has no fixed black *line*: a fixed
one would require tau(t)=phi(t), impossible at the closing
coordinate, which tau fixes and phi flips. Thus on merging,
black lines occur in paired bundles and blue lines stay
single. Open/closed quotas on the black incidences are
individually even. In the following abstract lift, ordinary
black multiplicity counts both edges of every bundle.

A complete test at this level of information is possible.
Given the converse-merged colored multigraph, specify which
nodes are fixed and which split into a converse pair, and
give each color's desired number of closed incidences at
each node. For an abstract matching with commuting reflection,
having odd unmerged class degrees and one closed end per line,
the following conditions suffice as well as being necessary:

1. Blue edges meet only fixed nodes, with odd blue degree
   at each fixed node. Every black edge multiplicity is even,
   including loops. Each paired node has half its ordinary
   degree odd. (The fixed nodes' total degrees are already odd.)
2. Each black closed quota is even. Divide black
   multiplicities and black quotas by two, treating each
   color independently. Write e_c(U) for the number of edges
   of that color with both ends in U (including loops) and
   r_c(v) for the closed quota. Require
   sum_v r_c(v)=|E_c| and e_c(U)<=sum_(v in U) r_c(v) for
   every set U. Quotas are nonnegative integers.

To prove 2, assign each edge to its closed endpoint (orient
it toward that end). An edge whose two ends lie in U must
be assigned inside U. Conversely apply Hall's theorem to
edges versus quota slots at their endpoints: every edge
subset has endpoints U and size at most e_c(U).
Loops consume exactly one quota. To lift, replace each
oriented black bundle by two oriented edges exchanged under
reflection. For a split node assign its first endpoint to
either class, and the reflected one to the other; at a
fixed node use two different half-edges on that node.
Each blue half-edge is fixed. Finally pair the two
half-edges of every line by complement. This constructs
the abstract slot system, and does not claim any tournament
realizes it. Different lifts of a link between two split
nodes can already choose different relative sheets.


### Quantifying the loss from merging the converse sheets

Hold the abstract oriented black bundles fixed and label the
bundles individually. On the subgraph induced by split nodes a
bundle either connects the same sheets or opposite sheets; mark
it by one sign. Interchanging the two sheets at a vertex toggles
all signs across its cut. Therefore the surviving data are exactly
the cycle sign products: set all forest signs to + by relabelling
and then each nonforest edge contributes an independent bit.
For E bundles, V split nodes and c components this gives
2^(E-V+c) abstract lift classes modulo sheet relabelling (not
modulo arbitrary permutations of the individually labelled bundles).
Loops are nonforest edges; directions do not change this count.

The genuine size-six merged graph has 22 split nodes, 157 such
bundles, one connected component and 136 independent bits in
this abstract model. At size seven the corresponding numbers are
184, 5104, 1 and 4921. These are counts of abstract ambiguities,
not of tournament-realizable lifts. This makes explicit which
relative-sheet information is discarded before one even asks
about tournament score profiles.

## A cycle packet restriction beyond degree parity

On closed tilings rotate the starting vertex of the rooted
Hamiltonian cycle. The resulting rho stays in the same
class, rho^n=1, and tau rho tau=rho^(-1).
A rotation packet length l divides n and n/l is odd:
the stabilizer consists of rotations realized by
automorphisms, and automorphism groups have odd order.
In a tau-stable packet the reflection acts on Z/l as
i -> a-i. It fixes precisely one tiling for odd l and
either zero or two for even l. A pair of packets exchanged
by reflection has no fixed tiles. These are statements
about rooted-cycle packets and their closed blue incidences,
not just the closure number n HC/|Aut|.

At size 6, the checker finds fourteen stable length-six
packets and two stable length-two packets, each with two
blue closed tilings. The remaining rotational packets are
seventy length-six and two length-two ones, exchanged in
pairs. At size 7 there are 252 stable length-seven packets
and four stable singleton packets, giving the 256 closed
blue tilings; 2088 further length-seven packets are exchanged.
The checker exhausts every closed tiling through size 7.

## An explicit counterfeit matching every colored closure quota

Define the score port z_i as free outdegree minus free
indegree at path position i, excluding the forced path arcs.
Complement sends z to -z. Thus a closed-to-open class port
can be joined only to a valid negative profile at the open
node in the indicated color. This is stricter than the
flow and rotation packet inventories, which do not decide
which endpoints can be paired.

Use 0-based path order and masks with the free pairs sorted
lexicographically, bit one reversing the default forward
arc. A node code is the minimum mask over both converse
classes. At n=5 two blue arrows (written closed -> open,
the opposite of the flow orientation above) are 4->6 and
22->13. Swap their open ends to 4->13 and 22->6.
This preserves every degree, every color-specific open/closed
quota, the triangle-count parity at both ends of these
arrows, and all per-node closed packets. But node 4's only
blue closed port has z=(1,2,0,-2,-1), and node 13's
only blue open port has z=(1,0,0,0,-1), not its negative.
So the new blue arrow cannot appear. Node 4 has unique
(raw blue,raw black) degrees (1,8); node 13 has unique
(3,10), making the counterfeit even nonisomorphic as a
colored weighted graph. Reorientation does not rescue it:
node 4's blue port in the genuine class data is closed.
The count/color/closure laws are therefore genuine layers
of constraints, not a characterization of actual metagraphs.

## A relational reading of the gain dial and of pair relays

On the [63-vertex dial](../grh_shared_reservoir_products_20261203/README.md),
the score differences between independently reachable states
are independent of which baseline is called zero. Differences
add when concatenating moves (a translation coordinate, not
a total ordering of all graph states). Carrying lets different
states or recipes produce the same arithmetic readout but
says nothing about whether they have the same future moves.
A valid recursive compression has to preserve the interface
that the next move can actually test. The Pollock pair relay
needed the exact singleton and pair sum, not just A/B/C.
Here the analogous exact first obstruction is the ordered
score port; for richer end attachments the
[endpoint path kernel](../isp_open_path_kernel_wilson_growth_20261203/README.md)
is finer still. This explains why degree totals and odd/even
parities fail to reconstruct the particular arrangement.
It does not settle which finite compression of the ports,
if any, remains sufficient at all later sizes.

Replay: node check.js.
