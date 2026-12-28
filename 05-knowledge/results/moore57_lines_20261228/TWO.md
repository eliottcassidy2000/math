# Propagation from 77 lines with a local contact bound

**PROVED.** Use the same girth-five exterior, graph $M$ and common-neighbor bounds $51\le\lambda\le57,\ \mu\le12$ as in [the 153-line criterion](PARTIAL.md). Impose one more condition. Every point outside any 53-clique has at most **four** contacts with it. Under these conditions **77 distinct 53-cliques** force completion, with no parallel classes initially specified.

This gives an equivalence for existence, since on a completed exterior the actual bound is three. Indeed each point has a parallel line disjoint from the given one, and its other three lines meet that line at most once. The actual lines are all the 53-cliques by the intersection bound of [the packing proof](PARTIAL.md).

## Two known lines at a point

Work with distinct 53-cliques as known lines. They share no edges by the same common-neighbor bounds. Let $y$ belong to exactly two known lines, and remove their other points from its neighborhood. The remaining 104 vertices form a graph $Y$ with two points per branch other than the branch of $y$. Each vertex of $Y$ has degree at least $51-2\cdot3=45$ in $Y$, since one of its at most four contacts with each removed line is $y$. Its degree is at most 57 by the upper bound on $\lambda$. Nonadjacent vertices have at most eleven common neighbors in $Y$ because $y$ is already a common neighbor.

Three independent vertices in $Y$ would have closed neighborhoods with union of size at least $3\cdot46-3\cdot11=105$. This is impossible. Pick two vertices $a,b$ in a single branch. The vertices nonadjacent to $b$ other than $b$ itself form a clique $A$ containing $a$, of size at least $104-1-57=46$. Define $B$ symmetrically. These cliques are disjoint and the remaining at most eleven vertices are neighbors of both $a,b$.

Each remaining vertex sees at least $45-10=35$ vertices of $A\cup B$. Thus it has more than eleven neighbors in one of $A,B$ and is adjacent to the entire clique, as any missed vertex would have too many common neighbors with it. It cannot be adjacent to both entire cliques by the degree bound. Two vertices assigned to the same clique are adjacent by the nonedge bound. This splits $Y$ into two cliques of size 52 by the branch constraint. Adjoin $y$ to each.

## The count at a stop

Whenever a point has exactly two known lines apply this rule. With three known lines use [one-line propagation](PARTIAL.md). A stopped set with a missing line now has $\delta_v\ge3$ at every active vertex. In the notation of the packing proof, $x=e/224$ is the fraction of missing lines, $p$ is the fraction of active points and $p\le4x/3$. For $e\le147$ we have $p<1$. The same spectral estimate gives
$$
 212x(1-p)\le(225/4)p(1-x)
    \quad\Longrightarrow\quad
 x\ge411/623,\qquad e\ge148.
$$
Thus any 77 known lines suffice.

The four-contact test only needs to be applied at the steps using two known lines. Failure on a verified line already disproves completion for that exterior. In the absence of this additional hypothesis the [153-line theorem](PARTIAL.md) applies. The wider question of forcing the full geometry from common-neighbor bounds alone remains open here.
