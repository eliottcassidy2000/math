# Recovering the conserved counts after squaring the comparisons

**PROVED.** Fix three branches $A,B,C$ in a labeled completion and use the [comparison gauge](FANO.md) at $B$. Use just the bits
$$
        b_Q(y,t)=\bigl(M_Q(y,A_t)-M_Q(y,C_t)\bigr)^2\pmod{71}
$$
for each visible exterior row $y$ outside $A,C$ and each label $t$ in $B$. These are the squares **after** restoring the baseline by the zero-sum identity. We discard every sign. The bits from **29 quartets** recover the contribution of these two endpoints to every pentagon weight at every leaf in $B$, and detect exactly the transposed sheets of the triangle $A,B,C$.

Consequently at a root, taking this fixed schedule for each designated $B$ and each unordered pair $A,C$ of other branches determines all $e_x(Q)$, all the sums $\sum_Q q_x(Q)$ at each leaf, and the internal hexagon count of every quartet. For the last assertion one also uses the row identities below. This is a statement about what the counts determine. The signed [21-chart theorem](FANO.md) uses only a single triple and recovers the full graph.

## A binary use of the comparison field

For each $y,t$, let $S(y,t)$ be the set of eligible intermediate branches $d$ for which either $F_d(y)=t$ or $G_d(y)=t$, in the [notation of the signed proof](QUARTETS.md). These alternatives are mutually exclusive at fixed $d$. There is at most one occurrence of each kind in the entire list. Hence $|S|\le2$, and $b_Q(y,t)$ lifted to $\{0,1\}$ is the parity of $|Q\cap S|$. In particular a cancellation has the same single-chart reading as no contact.

Use the 26 incident-edge quartets of the [girth-six schedule](QUARTETS.md#A-schedule-resilient-to-the-loss-of-a-rows-own-charts) for 52 of the 54 eligible branches. Write $p,q$ for the other two. The parities determine the ordinary part of $S$. Indeed two different answers would differ on a nonempty set of at most four edges, with even degree at every tested vertex. If a chart pair was lost because its common edge is the branch of $y$, the only two possible odd vertices are its ends. Add that edge when both are odd. This yields a nonempty even graph of at most five edges, impossible by girth.

Take three disjoint helper sets $J_1,J_2,J_3$ of ordinary branches of sizes $3,3,2$. Add
$$
           J_1\cup\{p\},\quad J_2\cup\{q\},\quad J_3\cup\{p,q\}.
$$
After removing the known helper contributions these give the two bits and their sum modulo two. Any ordinary branch loses at most one reading. A row in $p$ or $q$ loses two, but the bit of its own branch is absent and the other is measured. This proves the claim about $S$.

## Keeping the owner until after the inversion

Put $x=B_t$. The two endpoint marks of $x$ are $A_t,C_t$. For different $d,e$ among the 54 remaining branches, define
$$
        p^t_{de}=2-\#\{y:S(y,t)=\{d,e\}\}.
$$
The count is taken **after** recovering the sets across charts. It is not the number of visible cancellations in a single chart.

Let $u_d$ be the neighbor of $A_t$ in branch $d$ and $v_e$ the neighbor of $C_t$ in branch $e$. If $u_d,v_e$ are adjacent, they have no common neighbor and give the pentagon $x,A_t,u_d,v_e,C_t,x$. Otherwise there is exactly one common neighbor. It belongs to neither $d$ nor $e$ by the matching rule. It cannot lie in $A$ because it would have to be $A_t$, giving a second two-step route between $A_t,C_t$ via $v_e$ instead of $x$. Likewise it cannot lie in $C$. Thus it is an eligible $y$, contributing the two indicated labels. Reversing $d,e$ gives the only other possible contribution, and these two witnesses cannot coincide by injectivity. Therefore
$$
                  p^t_{de}=[u_d\sim v_e]+[u_e\sim v_d].
$$
The matrix on unordered pairs is a loopless 2-regular multigraph on 54 labels. In fact for each $d$, $u_d$ is not adjacent to $C_t$ by the unique common neighbor of the two marks. Its common neighbor with $C_t$ must be some $v_e$. The only additional cases to exclude are the neighbors in $A$ and $B$, ruled out by the direct matching $A_t\not\sim C_t$ and absence of the triangle $x,A_t,u_d$. The same argument in reverse gives a permutation without fixed points. Forgetting its orientation gives the stated degree two.

For each four-set $Q$ avoiding $B$, sum $p^t_{de}$ over the six choices $\{A,C\}\subset Q$ with $\{d,e\}=Q\setminus\{A,C\}$. Every pentagon counted by $e_x(Q)$ has exactly one such endpoint pair. This proves the recovery of all these weights and gives their [triple conservation law](W.md) from signless observations.

## Triangle transpositions and all internal hexagons

For $y=x=B_t$, let $P$ be the direct matching $A\to C$ in the $B$ gauge. The two lists $F_d(x),G_d(x)$ omit respectively just $\{t,P^{-1}t\}$ and $\{t,Pt\}$. Since $P$ is a derangement, their intersection has size
$$
        \#\{j:|S(x,j)|=2\}=53+[P^2t=t].
$$
This gives the transpositions on the designated triangle, hence the leaf sum of $q_x$ by [the ordered formula](W.md#computing-the-other-quartet-weight).

For a label $Y$ among the other 54, one can likewise count the bits at all 56 rows of branch $Y$. At $y\in Y$ denote its direct neighbors in $A,B,C$ by their labels $\alpha,\beta,\gamma$. The omitted labels of the two lists are
$$
       \{\alpha,\beta,P^{-1}\gamma\},\qquad
       \{\gamma,\beta,P\alpha\}.
$$
There is no equality $\alpha=\gamma$, since the route via $B$ already joins equal labels. Within each triple the entries are distinct by girth. The intersection of the omitted sets thus has size $1+[\gamma=P^2\alpha]$. Consequently the observable
$$
       c_Y=\sum_{y\in Y}\big(\#\{j:|S(y,j)|=2\}-51\big)
$$
counts precisely those inputs where transport via $Y$ is $P^2$. In labels identifying $A,C$ by their **direct** matching, transport via $B$ becomes $P^{-1}$ and transport via $Y$ becomes $P^{-1}\sigma_Y$. Thus $c_Y$ counts inverse agreements between $B$ and $Y$ at the base pair $A,C$. This gives the complete row of the [inverse-return matrix](../moore57_tips_20261228/OVERLAP.md), including the diagonal from $x\in B$. Its sum is 56. Varying the triple gives every such matrix, hence every internal hexagon count by adding the four triangle counts and six inverse agreements of [the tetrahedral identity](../moore57_tips_20261228/GAP.md#triangular-transports). This also recovers the original sum of $q_x$ over exterior leaves for each chart.

The [finite controls](check_unsigned.py) check every size-at-most-two support after each possible branch loss, and the endpoint, triangle and inverse-return formulas on the scaled degree-seven graph. They test the observation scheme and the formulas separately. Run `python3 -B check_unsigned.py | diff -u check_unsigned.out -`.
