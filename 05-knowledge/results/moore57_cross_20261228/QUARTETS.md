# Recovering all matchings from one comparison center

**PROVED, conditional on a completion for the recovery assertion.** In a labeled 57-branch Moore matching system fix three retained branches $A,B,C$. Label $A,C$ by their direct partners in $B$. Among the $\binom{54}{4}$ charts retaining this triple, a fixed family of **28** suffices to recover all $\binom{57}{2}=1596$ tables in this gauge. The input per chart is 55 signed comparisons of two proposed $E_7$ exchanges, always with center in $B$ and arms in $A,C$. Only the differences of readings on branches outside $A,C$ are used. In particular the recovery does not require a list of paths used to build the probes.

This gives a consistency test for proposed comparison data on any family containing these charts. Decode as below, reject any failed step, test all recovered tables for reciprocal perfect matchings and girth at least five, and regenerate the input. Passing is necessary and sufficient for a completion of those data. Whether any data pass remains **OPEN**.

## Signed data

Use the [two-arm identity](../moore57_tips_20261228/PROBE.md#an-edge-and-its-common-neighbors). For erased quartet $Q$, let $M_Q$ mark pairs in distinct retained branches with no retained route of length one or two. For retained $y$ outside $A,C$ write
$$
       d_Q(y,t)=M_Q(y,A_t)-M_Q(y,C_t).
$$
Taking $x=A_t$, $z=C_{t_0}$ for a fixed baseline $t_0\ne t$, the normalized difference of the two readings at $y$ is $d_Q(y,t)-d_Q(y,t_0)$. The 55 values recover the vector, since its coordinate sum is zero and $56$ is a unit modulo 71. The residues of the entries lift uniquely to $0,\pm1$.

In a completion each slot has exactly one route of length one or two to each slot on any other branch. Indeed the direct route and the 55 possible intermediate branches give distinct destinations by girth. For $d$ among the remaining 54 branches, and $y$ outside $A,C,d$, let $F_d(y),G_d(y)$ be the destination labels in $A,C$ via $d$. At fixed $y$ each list is injective in $d$. Also $F_d(y)\ne G_d(y)$ since equal labels would give a second route between the two destinations via $B$. Hence
$$
       d_Q(y,\cdot)=\sum_{d\in Q}(e_{F_d(y)}-e_{G_d(y)}).
$$

## A schedule resilient to the loss of a row's own charts

Call two of the 54 branches $p,q$. Index the other 52 by the edges of the bipartite graph
$$
        L_i\sim R_{i+s},\qquad i\in\mathbb Z/13,\quad s\in\{0,1,3,9\}.
$$
Its girth is at least six since the twelve ordered nonzero differences are distinct. Take the 26 incident-edge quartets, one per vertex. For a row $y$ in an ordinary edge branch $Y$, delete the two charts incident to $Y$ and omit its column. For rows in $B,p,q$ delete nothing. Write $c_d$ for the surviving incidence column of each available ordinary branch and $c_*=0$ for absence.

**All ordered differences $c_d-c_f$ with $d\ne f$ are distinct and nonzero**, including differences involving $*$. Indeed after deletion, weight-one columns sit on six different vertices at pairwise distance at least three in the remaining graph. A shorter path together with the path of length two or three through the deleted vertices would violate girth. Weight-two columns are the remaining edges. Disjoint supports reveal both columns by their signs. Overlapping edges yield $e_u-e_v$ from a path of length two, unique by absence of quadrilaterals and incompatible with two singleton columns. An edge minus an incident singleton yields $e_u$, with the singleton uniquely located at a neighbor of $u$, excluding a singleton at $u$ itself. The opposite sign is identical in reasoning. This exhausts collisions.

For each $y,t$ the data down these charts are precisely such a column difference, using $*$ if either list has no occurrence of $t$ among the ordinary indices. A zero difference means both absent since $F_d(y)\ne G_d(y)$. Thus all ordinary $F_d,G_d$ are known on every eligible row.

Fix any three ordinary helpers $J$. Add the charts $J\cup\{p\}$ and $J\cup\{q\}$. Subtraction gives $F_p,G_p$ and $F_q,G_q$ whenever the corresponding chart contains the row in its exterior. Only rows in the three helper branches now lack eligible values.

## Recovering the direct matchings

The rows of $B$ determine transport via every $d$ from $A$ to $C$ by
$$
              \sigma_d=(G_d|_B)\circ (F_d|_B)^{-1}.
$$
Together with $\sigma_B=I$ these 55 disjoint transports leave a unique direct matching $P:A\to C$, necessarily a derangement.

For $y$ in a nonhelper branch $Y$ outside $A,B,C$, denote its direct labels in $A,B,C$ by $\alpha,\beta,\gamma$. The unused labels after the 53 eligible $F_d$ and the unused labels after the 53 eligible $G_d$ pulled back by $P^{-1}$ respectively are
$$
        \{\alpha,\beta,P^{-1}\gamma\},\qquad
        \{\alpha,P^{-1}\beta,P^{-1}\gamma\}.
$$
Each set has three elements by uniqueness of routes. Their first-minus-second difference is exactly $\{\beta\}$ since $P$ is a derangement. Hence $\alpha=F_Y(B_\beta)$ and $\gamma=\sigma_Y(\alpha)$. Write $\alpha_Y$ for the recovered bijection to $A$.

For a helper row $y$ choose an ordinary nonhelper branch $E$. Its partner $z$ there is $\alpha_E^{-1}(F_E(y))$. Now $\alpha_Y(y)=F_Y(z)$, giving $\beta$ by inverting $F_Y|_B$ and $\gamma$ by $\sigma_Y$. Finally the partner of any row $y$ in another branch $d$ outside $A,B,C$ is $\alpha_d^{-1}(F_d(y))$. Where the required value is absent, use the reciprocal direction from $p$ or $q$. This proves the claim.

The [finite check](check_quartets.py) tests all ordered differences for every deletion and no deletion. Run `python3 -B check_quartets.py | diff -u check_quartets.out -`. It concerns the schedule only.
