# Reconstructing the whole graph from 15 branches

**PROVED with FINITE-EXACT integer bounds.** Fix **any** four marked branches of **any** rooted labelled degree-57 Moore graph. Choose 11 of the remaining 53 branches uniformly without replacement. Reveal the 15 full stars, meaning every leaf matching incident to any of those branches. A deterministic polynomial-time procedure recovers the whole labelled graph with probability at least
$$
 \frac{391609}{1915560}>\frac15 .
$$
The probability is only over the choice of branches. No distribution on graphs or permutations is assumed. A successful choice is recognizable from the revealed data alone. The graph may of course fail to exist.

This differs in quantifiers from the [uniqueness result for any 28 stars](../moore_branch_star_uniqueness_20261129/README.md). Here for each solution there are many suitable 15-sets extending the prescribed four. We do not require a single choice to serve all solutions in a given chart.

## What the certificate contains

At a root there are 57 parents, each with a branch of 56 leaves. The tree is known. The initial [four-branch chart](../moore57_six_20261227/README.md) fixes 218 matching tables. The extra 11 stars add 517 tables, leaving 861 unknown. For a pair of hidden leaves in different branches, cross it out if it is joined by a known path of length two or three. Such an edge would create a triangle or a square. Let
$$
 F_0=\#\{\text{uncrossed unordered hidden pairs in different branches}\}
           -56\binom{42}2.
$$
This number is available before decoding. In any completion it counts exactly the surviving false options. The main inequalities are
$$
 \mathbb E F_0\le\frac{1523951}{102},
 \qquad
 \text{a stall on extendible data implies }F_0\ge18780.                 \tag{1}
$$
Markov's inequality proves the stated guarantee. At least one choice has $F_0\le14940$. For **any** proposed 15-star input with $F_0<18780$ the decoder decides existence and uniqueness of a completion of that input. Inconsistency, a stall or a failed final graph test in this range proves nonexistence for that input.

## A deterministic decoder

Repeat the following rules until no change is possible. Discard options in already occupied matching positions at either end and repeat the short-path deletions using all known edges. Reject a contradiction. Fill any position with a unique remaining partner. A leaf is settled once all its edges are known.

For an unresolved candidate $xy$ write $d_x$ for the number of branches into which $x$ still needs a neighbor. Count settled leaf neighbors $t$ of $y$ for which there is no known path of length at most two from $x$ to $t$. **Force $xy$ if this count is at least $d_x$**. Test both directions.

Indeed, if $xy$ is absent in a completion, each counted $t$ needs a midpoint with $x$. Adjacency to $t$ would already be known since $t$ is settled. The midpoint requires a new edge from $x$ because all edges at $t$ are known. The new neighbor in the branch of $y$ cannot work, as $t$ already meets $y$ there. Each remaining new neighbor can serve at most once, since otherwise it and $y$ would have two common neighbors. Only $d_x-1$ choices remain.

Once all positions are filled check the Moore equation, for instance by the [field test](ROOTS.md). All rules are necessary in every completion. The process is polynomial in the size of the labelled input by scanning all pairs at each change and only deleting candidates or adding edges.

## How many false options can survive?

Fix an actual graph and write $A$ for the four marked branches. Fix $x$ in branch $i\notin A$. A false option $y$ in branch $h\ne i$ has a unique midpoint in a third branch $b$. For survival we must have $i,h,b$ outside the revealed set. Before choosing the additional eleven, there are at most $52\cdot51=2652$ such $y$ for this $x$, since $h,b$ outside $A\cup\{i\}$ determine the two-step route.

Let $w$ be the midpoint. The 56 neighbors of $x$ other than $w$ match bijectively by adjacency onto the 56 neighbors of $y$ other than $w$. In fact each such neighbor of $x$ is nonadjacent to $y$ and has a unique midpoint with it. The midpoint cannot be $w$ by triangle exclusion. No two use the same midpoint by square exclusion. Remove the two pairs involving parents, which use the leaf of $y$ in branch $i$ and the leaf of $x$ in branch $h$ respectively. The remaining edges give a derangement $\pi$ on the 54 branches outside $i,h,b$. Write $x_p,y_q$ for the neighbors there. An arc $p\to q$ means $x_p$ is adjacent to $y_q$. If both branches are revealed then $x,x_p,y_q,y$ is a known three-edge path. Consequently survival requires the 15 revealed labels to be independent on the cycles of $\pi$.

Keep only the $y$ for which $A$ is independent. Define

* $j$ as the number of gaps with exactly one unmarked vertex between consecutive marks on these cycles, including a marked two-cycle with the same mark at both ends,
* $t$ as the number of two-cycles disjoint from $A$.

The key bounds for this **same** $x$, summing over $y$, are
$$
                      \sum_y j\le4^2\cdot52,\qquad
                      \sum_y t\le\binom{52}{2}.                       \tag{2}
$$
For an arc $p\to q$ the leaf $y_q$ is forced to be $z_{pq}$, the neighbor of $x_p$ in branch $q$. Thus a gap $p\to u\to q$ with marked endpoints forces $y$ to be a common neighbor of $z_{pu}$ and $z_{uq}$. These lie in different branches so at most one $y$ can use this triple. Similarly an unordered unmarked two-cycle $\{p,q\}$ forces $y$ to be a common neighbor of $z_{pq},z_{qp}$. This is why bounding each permutation separately would lose information.

Removing the four marks and their neighbors leaves $42+j$ free positions. They form untouched cycles with at most $t$ two-cycles and at most $4-j$ paths. Each marked gap of length at least two contributes a path after deleting its two end positions, possibly empty.

Let $B(n,k,t,p)$ bound the number of independent $k$-subsets on $n$ vertices in such a union with at most $t$ two-cycles and at most $p$ paths. Use 1 for $k=0$ and zero if $2k>n+p$. For $p>0$ take the maximum over path lengths $0\le l\le n$ of
$$
             \sum_i\binom{l-i+1}{i} B(n-l,k-i,t,p-1).
$$
Otherwise take the maximum over $2\le l\le n$, excluding 2 if $t=0$, of
$$
             \sum_i \frac{l}{l-i}\binom{l-i}{i}
                         B(n-l,k-i,t-\mathbf1_{l=2},0).
$$
Use only feasible $i$ on the first component, with $0\le i\le k$, and zero for an empty maximum. These are the independent-set counts on a path and a cycle, by leaving a gap between chosen vertices. Maximizing again in each summand is a valid upper bound even if different lengths would attain the inner maxima.

The [integer check](check_stars.py) tests all $0\le j\le4,\ 0\le t\le23$ and gives
$$
 \frac{1484\cdot2652}{\binom{53}{11}} B(42+j,11,t,4-j)
            \le10994+4913t+4750j .
$$
Here $1484=53\cdot56/2$ counts the possible first leaves with the correction for ordered pairs. The denominator includes choices containing $i,h,b$, which cannot survive. Sum using (2) to obtain
$$
 \mathbb E F_0\le10994+
       \frac{4913\binom{52}2+4750\cdot832}{2652}
       =\frac{1523951}{102}.
$$

## A stalled graph must still need 18,780 edges

Assume the partial input extends and fix any completion. At a stall let $W$ be the unsettled leaves, $m=|W|>0$, $r_x$ the number of actual leaf neighbors in $W$, $d_x$ the number of edges still needed at $x$ and $D=\sum_W d_x/2$. Every unresolved position must have a false option as well as a true one. Each false option serves at most two positions. Thus $F_0\ge D$.

For a true unfilled edge $xy$, every settled leaf neighbor of $y$ qualifies for the forcing rule, since its unique midpoint to $x$ is $y$ and $xy$ is still unknown. At a stall this gives
$$
 1\le d_x\le r_x\le41,\qquad d_x+r_y\ge57,\qquad d_y+r_x\ge57 .
$$
Consequently $d_x\ge16$ on $W$. At a vertex of minimum $d$, the $d$ unfilled neighbors have at least $\max(d,57-d)$ neighbors in $W$ each, with their lists disjoint except at the chosen vertex by girth. Hence
$$
 2352\ge m\ge1+d(\max(d,57-d)-1)\ge641 .
$$

Apply the [two-moment argument](SEPARATION.md) now with **15** known stars. For branch occupancies $m_i$ of $W$, the leaf equation gives
$$
 \sum_{\rm leaves} r_x^2 +\sum_W r_x=56m+m^2-\sum_i m_i^2.
$$
The 15 revealed branches each have $r$-sum $m$. The hidden branches have total $41m$. By Cauchy on the revealed branches and on the 42 occupancies, and by $r^2\ge2ar-a^2$ on the remaining hidden leaves outside $W$, we get
$$
 \sum_W p_a(r_x)\le F_a(m)=(56-82a)m+\tfrac{17}{24}m^2+a^2(2352-m),
 \qquad p_a(r)=r^2+(1-2a)r.
$$
For $b>0$ take
$$
 C=\min\frac{e p_a(r)+d p_a(s)+2bde}{d+e}
$$
over $16\le r,s\le41$, $57-s\le d\le r$, $57-r\le e\le s$. On each unfilled edge these are its endpoint neighbor counts and needs. Multiply the lower bound by $1/d+1/e$ and sum over unfilled edges. Each unsettled vertex receives total weight one. Hence
$$
 D\ge (m C-F_a(m))/(2b).
$$
This is concave in $m$. The [five interval checks](check_stars.out) minimize at the endpoints and give $D\ge18780$ throughout. The finite calculation ranges over 44,226 local tuples for each of the five choices of $a,b$ and uses exact fractions. This proves (1).

**Reproduction.** Run `python3 -B check_stars.py | diff -u check_stars.out -` here. This checks the finite inequalities. It does not enumerate star assignments.
