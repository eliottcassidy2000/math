# From 272 determining tables to 262

**PROVED with FINITE-EXACT bounds.** For every exact labelled degree-57 Moore graph in any [legal four-branch chart](../moore57_six_20261227/README.md), some subset of at most **262** exterior matching tables determines the graph. Supply their positions and permutations along with the given 218 tables. The [decoder](local_decode.py) then recovers all remaining tables without search. The subset can depend on the solution. The bound does not supply the entries or imply that any solution exists.

The [272-table proof](../moore57_exact_20261227/COUNT.md) counts possible partners averaged over an order. Here we choose the next table within each star to eliminate as many false options as possible and combine this choice with the [15-star stopping bound](../moore57_exact_20261227/STARS.md).

## The simultaneous forcing rule

Keep $p$ entire stars fixed. A star specifies every matching incident to a branch. Write $h=57-p$, $n=h-1$ and $m=p+1$. Take one of the remaining $h$ branches as source. Its $n$ tables into the other remaining branches are to be completed. For the proof, fix an actual solution and call each nonedge still under consideration a false option. The decoder never needs a list of the true answers.

Remove candidates conflicting with an occupied position at either end, or with a known path of length two or three. Repeat both of the following inferences.

* Fill a position with a single remaining partner, testing both ends of each matching.
* For a source leaf $x$ and a leaf $t$ on a fully known branch with no known direct or two-step route from $x$, the midpoint must be a remaining possible neighbor of $x$ among the known neighbors of $t$. Fill the edge if the choice is unique.

If no choice exists the input is impossible. In a completion the second rule is forced by the unique midpoint property. The implementation also applies it to any settled leaf in a different branch. The role of the rule is to keep all $p$ projections of the **same** proposed neighbor.

## Two directions of counting

At a stall within the source star let $k$ be the number of its still unresolved tables and $F$ the number of surviving false options in those tables, oriented from the source. We count the options deleted when one such table is supplied.

**One false option costs $m$ possible disclosures.** For a false $xy$ into target branch $j$, it is eliminated if table $j$ is supplied. For each fully known branch $a$, let $y_a$ be the neighbor there. The neighbor matching for a nonedge in [the earlier proof](../moore57_exact_20261227/STARS.md) gives a path $x,z_a,y_a,y$. A known midpoint for $x,y$ or a known three-edge path would already exclude $xy$. In particular $y_a$ is not the midpoint of $x,y$. Here $z_a$ must be a leaf, since $y_a$ is outside the source branch. The $z_a$ are distinct, in different target branches, and no $z_a$ is in branch $j$, since $y_a$ already meets $y$ there. Every $xz_a$ is still unknown. Each of these $p$ additional tables would eliminate $xy$. Thus $k\ge m$ at a nonempty stall, and some table deletes at least $\lceil mF/k\rceil$ false options.

**One true position costs at least $m$ false options.** For any unresolved true $xy$ in table $j$, one alternative must remain in that table at $x$. For each of the $p$ known $y_a$, the midpoint to $x$ is $y$ and is not yet determined. The second forcing rule requires an alternative $y'$ adjacent to $y_a$ and still possible at $x$. Such a $y'$ cannot be in $j$. The alternatives for different $a$ are distinct since $y$ and $y'$ cannot have two common neighbors. Filling table $j$ deletes all of them by the newly known paths through $y$. These counts for different source slots are disjoint.

Each unresolved table has at least two unfilled positions on the source side by bijectivity, with at least one false option each. Thus $F\ge2k$. If $F>2k$ then some table has at least three false options. It must have at least three unfilled source positions, since a residual two-by-two matching has at most two false entries. That table deletes at least $3m$ options. This last improvement uses the inverse matching.

## A finite recurrence

Let $b(k,q)$ be a necessary lower bound on $F$ if at most $k$ source tables remain unresolved and even the best sequence requires at least $q$ requests after free propagation. Set
$$
 b(k,0)=0,\qquad b(k,q)=\infty\quad (q\ge1,\ k<m+q-1),
 \qquad b(k,1)=2m\quad(k\ge m).
$$
For $q\ge2$ in range set $x=b(k-1,q-1)$ and
$$
 r=\max\left(2k,\left\lceil\frac{kx}{k-m}\right\rceil\right),
 \quad s=\begin{cases}
 r,&r=2k,\\
 \max(r,x+3m),&r>2k,
 \end{cases}
 \qquad b(k,q)=\min\{b(k-1,q),s\}.
$$
Indeed at a stall with exactly $k$ unresolved tables **every** choice still needs at least $q-1$ further requests. The table with the largest guaranteed loss leaves at most $F(1-m/k)$, yielding $r$. If $r>2k$ one can also choose the table with three unfilled positions. If fewer than $k$ tables are active use the other term of the minimum. The infinite cases in the [checker](check_budget.py) are represented by an integer exceeding the full physical option count.

## Averaging the source order and stopping early

Use a uniform random order on exterior branches, always completing the next source star. Within a star choose the best order for the fixed solution. In bounding its cost we may ignore any other information already inferred about future stars.

Let $F_p$ be the total number of unordered surviving false pairs just after the short-path test using the first $p$ full stars alone. Use the [directed-gap and overlap bounds](../moore57_exact_20261227/COUNT.md) $E_p\ge\mathbb E F_p$ and $f^{\rm loc}_p$ from Sections 1 and 2 there. The next source has mean initial count $2F_p/h$ conditional on the prefix, and individual count at most $M=\lfloor56n f^{\rm loc}_p\rfloor$.

Form the increasing concave bound $g_p(t)$ given by the largest mean $q$ on the finite list $(b(n,q),q)$ with $b(n,q)\le M$, subject to mean first coordinate at most $t$. This is a linear optimization with a probability sum and one budget constraint. Its extreme distributions have at most two atoms, enumerated exactly. The bound is constant past the last cost and $g_p(0)=0$. Therefore the expected number of requests at this stage is at most $g_p(2E_p/h)$.

For $p\ge15$ it is **zero** when $F_p<C=18780$. Indeed the [stall proof](../moore57_exact_20261227/STARS.md) uses any 15 known stars to bound the number of vertices still active. If additional stars are known, all its moment and degree inequalities remain valid on the same 42-branch ambient set. The remaining true needs still require at least as many surviving false options. The decoder can complete immediately in this case. For $F_p\ge C$ concavity gives
$$
                g_p(2F_p/h)\le (F_p/C)\,g_p(2C/h).
$$
After averaging, take the smaller of the two bounds at each stage. Starting at 28 stars no false options survive because $n<m$. The [sum](check_budget.out) for $4\le p\le27$ is at most **262.409123**. Hence some order requests at most 262 tables in total.

Supplying those true tables in advance preserves every necessary inference. A singleton cannot lose its true option and a previously required midpoint either remains necessary or is already filled. Thus the ordering is not part of the certificate. The final capacity-based decoder can be run after all singleton inferences, since we used its stall bound only to terminate the whole reconstruction.

## Controls

Run `python3 -B check_budget.py | diff -u check_budget.out -` and `python3 -B check_local_decode.py | diff -u check_local_decode.out -` here. The first is a rational bound for all charts. The [second](check_local_decode.out) treats all 50 Hoffman–Singleton roots, all choices of two complete stars and all choices of one more table. Every one of the 10,500 inputs completes. The first round fills 24 positions by ordinary singleton forcing plus 24 by the new midpoint rule. The second fills six more. On the two known degree-57 charts with the four initial stars alone these rules stall. The [supply obstructions](../moore57_six_20261227/README.md) still carry additional information.
