# Five exchanges leave at most 70 hidden lines

**PROVED, conditional on completion.** Five doubled $E_7$ exchanges can be chosen so that their nonzero coordinates together identify at least **154 of the 224 lines**. Every remaining line then follows by [peeling](PARTIAL.md). This improves the 38-probe construction in [the exchange note](E7.md) when auxiliary exterior calculations are allowed in choosing the trees. We count five complete exchanges, and explicitly account for the shorter calculations below.

## One exchange recovers all its nonzero lines

Use the signed nodes, 53-point lines, edge neighborhoods $W_{xy}$ and observed vector $g=(4I+M)w$ of [the exchange note](E7.md). For each edge, plurality on $W_{xy}$ gives the value $n_C$ of its hidden line. Fix a nonzero residue. Of the $14\cdot4=56$ incidences contributed by the fourteen signed slots, at most four can give this residue on lines hit just once, because all weights are distinct. Each other line of that residue uses at least two incidences. So at most $4+(56-4)/2=30$ lines have this residue.

Each such line has at least $53-29=24$ points on no other line of that residue. At every such point precisely 52 incident edges have the residue, and these edges give the full line. Conversely a count of 52 means just one such line through the point. Thus the nonzero lines can all be read and deduplicated, regardless of collisions in their individual values.

## Greedy placement

Build each exchange in the connected order
$$
                   7,\ 6,\ 5,\ 1,\ 3,\ 2,\ 4 .
$$
The first node may be any ordered pair in one branch. At each further node transport the parent pair to a fresh retained branch, avoiding all undesired contacts. When placing 2, also forbid the two possible vanishing triples $\{2,7,-5\}$ and $\{-2,-7,5\}$. Each costs at most one branch. Indeed the earlier two slots of that triple are on at most one common line, and the corresponding parent slot has at most one neighbor on that line. The latter follows because line members cannot share a retained midpoint. Thus every line touched during construction is nonzero at the end.

Let $c$ count the union of lines already recovered by earlier probes and lines touched by the current partial tree. To begin a probe, the mean gain from a random pair in a fixed retained branch is $(224-c)/28$, since every untouched line has one point there. Take a pair maximizing gain.

For a subsequent node suppose $m$ nodes have been placed. Put $a$ equal to the number of already placed tree neighbors of the parent, and $f$ equal to the number of earlier nodes at tree distance at least three from the parent. Out of the 52 possible receiving branches, the number forbidden is at most
$$
         b=3(m-1)+2f+2\mathbf1_{\text{placing node 2}} .
$$
Indeed $m-1$ branches are already occupied besides the parent. For each of the $m-1$ earlier nonparents, contacts between the new pair and that earlier pair exclude at most four branches by uniqueness of common neighbors. At distance one or two from the parent, same-sign contacts in a fresh branch would make a triangle or quadrilateral, so only the two opposite-sign contacts need exclusion. Include also the two cancellation exclusions just described.

The 52 retained neighbors of each parent slot touch $52\cdot4=208$ distinct lines, since no two can share a line. All four lines of the parent slot itself are absent, and are already in $c$. So at least $212-c$ of those 208 lines are fresh. The two transported slots in a receiving branch touch disjoint sets of lines. The $a$ branches occupied by tree neighbors of the parent would contribute zero gain, as both transported slots are already in the tree. Every other forbidden branch costs at most eight. Maximizing the gain on the allowed branches therefore takes $c$ to at least
$$
 c+\max\left(0,\left\lceil
     \frac{2(212-c)-8(b-a)}{52-b}
 \right\rceil\right).
$$
One may discard extra choices to have exactly $52-b$ branches, since the same loss bound applies. Both update rules are nondecreasing functions of $c$. With $(b,a)$ in the order $(0,0),(3,1),(6,1),(11,1),(16,2),(19,1)$ the successive guaranteed totals after full probes are
$$
                  52,\quad91,\quad119,\quad139,\quad154 .
$$
The [checker](check_five.py) gives the bound at each intermediate step. No independence assumption enters the count.

## Choosing the probes without hidden labels

At each proper nonempty prefix, use the signed weights of just the placed nodes in $(4I+M)w_{\rm prefix}$. These are auxiliary readings, without an eigenvector assertion. The same plurality proof works with at most twelve distinct nonzero weights. Its edge output is nonzero exactly on the lines touched by the prefix, by the cancellation exclusion. For a candidate new slot, count its incident edges marked by any earlier probe or the current prefix and divide by 52. This gives its number of already touched lines, so subtract from four for the gain. Add the gains on a pair because they are in the same branch.

For the cancellation exclusions, the auxiliary contrast $d_7-d_5$ on the placed nodes has four nonzero entries of multiplicity two per sign. Its edge plurality identifies a line through $+7,-5$ by the value 2, and a line through $-7,+5$ by $-2$. Check for those values among the edges at the proposed $+2,-2$, respectively. This excludes exactly the two vanishing triples.

Thus six prefix readings and one additional four-slot reading per exchange suffice for the scouting, besides each full exchange. The count five refers to actual seven-swap exchanges. It amounts to an existence and recovery bound for a given complete exterior. The initial girth test, the final clique partition test and the issue of whether any such exterior exists remain separate.
