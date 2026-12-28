# Exterior probes before there are any lines

**PROVED.** Take arbitrary reciprocal matching tables on 53 branches of 56 slots with leaf graph $L$ of girth at least five. Let $M$ join points in different branches with no direct or two-step route in $L$. A restricted star in $M$ is an induced five-tip star with at least three tips in one branch.

* Two proposed $E_7$ exchanges give a signed common-neighbor test independent of any hidden lines. Seven choices of center branch recover the **exact** common neighbors of an edge. They detect both types of restricted star.
* Under the edge bound $\lambda\le57$, one pair of probes with fewer than 45 positive double hits at a missing edge forces a restricted star somewhere.
* A different exchange on eleven pairs can exhibit five pairwise independent tips in five distinct branches. One such certificate forces at least 22 restricted stars under the same edge bound. This second test finds a sufficient obstruction. It is open here whether every exterior violates the edge bound or contains a restricted star.

## A two-root identity on every candidate

Use $R=4I+M$ and the [changing Fibonacci coordinate](../moore57_exact_20261227/ROOTS.md), now applied to the **retained** adjacency. Work on vectors of sum zero in every branch, modulo 71. The short-route identity gives $R=56I-L-L^2$ there. Thus for $U_L=54L+62I$,
$$
        (U_L-14I)(U_L-56I)=5(L^2+L-56I)=-5R .
$$
A reading is the vector $g(w)=Rw$ of exterior residues. A proposed exchange means the compressed tree has a null vector modulo 71 and $w$ is the corresponding sum of signed pair differences. If a completion exists, the same tree really exchanges the roots on the full graph by [the swap lemma](../moore57_local_20261227/EXCHANGE.md). The retained operator alone is not assumed to have only these roots.

## An edge and its common neighbors

Choose points $x,z$ in distinct branches $A,C$. For another branch $B$ let $\sigma:A\to C$ be transport through the two matchings via $B$. If $\sigma x=z$ the points have a two-step route and are nonadjacent in $M$. Otherwise put $u=\sigma^{-1}z$ and $v=\sigma x$.

At the center of $E_7$ in $B$ use the ordered pair of the neighbors of $z$ and $x$ there. Build two trees sharing the six-node path and differing only in the short arm, placed in $C$ or $A$. The [common-path construction](../moore57_lines_20261228/E7.md#two-probes-label-a-pair-of-target-branches) uses just retained girth. With the node weights of that note the difference of the two proposed exchange vectors is
$$
                    w_C-w_A=-42(e_x+e_z-e_u-e_v).
$$
Compute
$$
 H_B=\frac{g(w_C)-g(w_A)}{-42}
     =-\tfrac13 (U_L-14I)(U_L-56I)(w_C-w_A).
$$
Here $5\cdot42\equiv-3$. At $x$ the output is $4+M_{xz}$, since $x,u$ lie on one branch and $x,v$ share a retained neighbor. This decides whether $xz$ is an edge. It also gives any desired single $M$ entry with at most two readings, using the known diagonal blocks for points on the same branch.

Now let $xz$ be an edge. For $y$ outside $A,C$ the signed representative is
$$
                 H_B(y)=M_{yx}+M_{yz}-M_{yu}-M_{yv}.
$$
Define $D_B(x,z)$ to be those $y$ where this is 2. They really are common neighbors. As $B$ varies, $u$ runs without repetition in $A\setminus\{x\}$ by absence of quadrilaterals through $z$. The same holds for $v$ in $C\setminus\{z\}$. Each common neighbor $y$ has only three contacts left on each of those two branches. Thus at most six choices spoil a given $y$. **For every seven** different choices,
$$
                   M(x)\cap M(z)=\bigcup_B D_B(x,z).
$$
As a finite-field count on any one choice, sum $(t+2)(t+1)t(t-1)/24$ over $t=H_B(y)$ outside $A,C$. This polynomial selects precisely 2 on the five possible signed values. If $\lambda\le57$, the least residue equals $|D_B(x,z)|$.

For a completed graph each of the two outside slots $u,v$ contacts at most three points of the line through $x,z$. Neither can belong to it, because a line meets $A,C$ only once each. At least $51-6=45$ of its interior points therefore contribute 2 **at every choice of $B$**. If $\lambda\le57$ holds everywhere, failure of this quartic lower bound implies that some restricted star exists by [the local equivalence](../moore57_lines_20261228/STARS.md). This implication uses that equivalence. The following recovery also locates the offending tip sets directly.

For a center $x$ fix a branch $C$ other than its own and find the four points $z_i$ of $M(x)$ there. For each $i$ take the above seven-set union $Y_i$ on the edge $xz_i$. The exact star tests at $(x,C)$ are as follows.

* The union of the four $Y_i$ must have size 204. Otherwise some member of $M(x)$ outside $C$ misses all four tips there. One can also check size four per remaining branch.
* For each $i$ the members of $Y_i$ in no other $Y_j$ must form a clique. Two nonadjacent members give the other two tips alongside $C$'s three tips different from $z_i$.

These tests are equivalent by the [selector argument](../moore57_lines_20261228/STARS.md). With the four incident edges already named, the masks cost at most 56 readings. Adjacency tests within the masks are separate. The purpose is to preserve the identities of common witnesses when reading the two-root product. Counting contacts alone misses the twisted local example in the same note.

## Transport excess forces many restricted stars

Put
$$
          T=(I+L)R=R(I+L).
$$
Commutation holds on contrasts by the quadratic expression for $R$ and on branch constants by the uniform matching and missing counts. Thus $T$ is symmetric. Its entries on the diagonal and on $L$-edges are four. Else $T_{xp}=k$ counts $M(x)\cap L[p]$, where $L[p]$ is the closed retained neighborhood. Its $k$ members are independent in $M$, in distinct branches, since each pair has an $L$-route via $p$ or directly.

Suppose $k\ge5$ and $\lambda\le57$ on $M$-edges at $x$. Inspect these $k$ tips in the 52 groups of four at $x$. In its own group give each tip just itself as its contact. In all others take its actual $M$-contacts. Let $a$ count tip-group pairs with no contact, $b$ count those with at least two, and $c$ count pairs of tips selecting the same unique point, summed over groups. Since the total number of contacts is at most $58k$,
$$
            b\le 6k+a,\qquad c\ge52(k-4)-a-b .
$$
The latter is the four-bin bound on collisions of singleton contacts. Every uncovered tip-group pair gives a four-plus-one restricted star. Every collision gives a three-plus-two star, since the two tips are independent and neither can be the selected point itself. These stars are all distinct, as the branch carrying at least three tips and the remaining tips are determined. Consequently
$$
                       a+c\ge23k-104 .
$$
The same applies at $p$ if the edge bound holds there. Thus one entry $T_{xp}\ge5$ forces at least **22** restricted stars under the global edge bound. The first obstruction is the failure of entrywise nonnegativity of $4J-T$, which in a completion equals $NDN^t$ in the [uncolored notation](../moore57_lines_20261228/COLOR.md).

## A tree whose five transported arms detect the excess

The three arms at the $E_7$ center and the center itself supply only four independent slots by the guaranteed short paths. We seek a doubled tree with at least four arms at a center and an integer determinant annulled modulo 71. The first such tree has **eleven** vertices and actually five arms. This minimum and uniqueness among all doubled trees at that order are [FINITE-EXACT](check_probe.py). We make no claim for partially doubled trees.

Number the center 0. Its five children are $1,2,3,4,6$. Add the edges $45,67,78,69,9\,10$. For adjacency $F$ the compression $I+2F$ has determinant $1065=15\cdot71$, center cofactor $-99$ and null vector modulo 71
$$
           (1,-2,-2,-2,-23,-25,-7,19,33,19,33).
$$
As for $E_7$, each node is an ordered pair on a fresh branch and the two slots are transported along every tree edge with no other retained contacts. Put $d_i=e_{p_i}-e_{q_i}$ for its differences, $p=p_0$ and $w$ the weighted sum given by this vector. Use an observation point $x$ outside the 22 slots. Then $r_i=g(d_i)(x)$ belongs to $\{-1,0,1\}$. Consider two masked readings. Subtract the unwanted node contributions from $g(w)(x)$ and for the second mask negate the central term as well. All corrections are computable by the paired $E_7$ formula above or directly from the exterior. The two residual readings are
$$
 \begin{aligned}
  h&=-2(r_1+r_2+r_3)-23r_4-7r_6,\\
  h'&=-r_0-2(r_1+r_2+r_3)-23r_4.
 \end{aligned}
$$
The value $h=35\bmod71$ occurs exactly for five $+1$ child readings. Indeed the signed sum ranges from $-36$ to $36$ and $+35$ is impossible, since starting at $36$ the least positive drop is two. The value $h'=-30\bmod71$ is likewise equivalent to five $+1$ readings on $0,1,2,3,4$. Either event proves $T_{xp}\ge5$.

Conversely, given $T_{xp}\ge5$, take five neighbors of $p$ in $M(x)$ for the first test if $p\notin M(x)$, or four plus $p$ for the second otherwise. Use their actual branches as the indicated children. A choice of $q_0\ne p$ determines all the opposite slots. Reject choices for which any of the five opposite slots is in $M(x)$, costing at most $5\cdot4=20$. Keeping $x$ out of the slots costs at most one further choice. A positive child contacting a negative child in a different branch excludes at most one choice per ordered pair of branches, at most 20 in all. Two same-sign children cannot contact since they share a parent, and between parent and child branches the perfect matching already uses both slots. Thus at least $55-20-1-20>0$ choices remain.

Complete the tree in parent-first order. With $m\le10$ nodes already placed, the 52 receiving branches exclude $m-1$ occupied branches other than the parent and at most $4(m-1)$ possibilities for a contact to an earlier nonparent, by uniqueness of a common retained neighbor for each slot pair. Avoiding $x$ costs at most one more. This proves existence of a masked exchange certificate for **every** transport excess.

### No auxiliary readings for a first small excess

If $5\le\max_p T_{xp}\le7$, the tree can be placed so that all the unwanted slots are outside $M(x)$, and the raw reading itself then suffices with the stated support conditions. In the first case keep $q_0$ outside $M(x)$ too, at cost at most four additional choices, giving raw residue 35. In the second keep the pair at child 6 and every subsequent pair outside $M(x)$, with $r_0=1$ specified. The raw residue is then $-28$, equivalent to $h'=-30$ under the support conditions.

For the placement count, complete in order $6,7,9,8,10,5$, skipping 6 when already present. Avoiding $M(x)$ costs at most $2\cdot7$ choices at each step by the bound on $T$. For an earlier nonparent at tree distance one or two from the parent the same-sign exclusions are automatic by girth, saving two choices per such node. The resulting upper bounds for forbidden choices are all strictly below 52, as [checked here](check_probe.out). This last small-excess form uses the declared absence of contacts on the unused slots. A single unqualified residue could also be produced by those slots.

Run `python3 -B check_probe.py | diff -u check_probe.out -`. The checker enumerates all rooted tree shapes with root degree at least four through eleven vertices by multisets of child shapes, computes their adjacency determinants by the forest recurrence, and checks the field scores, the lift from 35 and the placement counts. No search over degree-57 graphs is claimed.
