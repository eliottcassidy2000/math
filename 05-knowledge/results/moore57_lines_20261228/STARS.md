# Forcing the lines by small stars

**PROVED.** Fix a system of reciprocal permutations on 53 branches of 56 leaves. Its leaf graph $L$ must have girth at least five. Write $M$ for the graph of pairs in different branches without a one- or two-step route in $L$. Each leaf has four neighbors in every other branch in $M$. Here all adjacencies, common neighbors and induced subgraphs refer to $M$.

A **restricted star** is an induced $K_{1,5}$ with at least three tips in one branch. Only two distributions need be considered. Four tips in one branch leave a single other tip. With three in one branch, the other two may be in the same or different branches. Write $\lambda(x,y)$ for the common-neighbor count of an edge and $\mu(x,y)$ for that of a distinct nonedge.

The exterior extends to a Moore graph **if and only if** both of the following conditions hold.

1. Every edge has $\lambda\le57$.
2. There is no restricted star.

One can restrict the centers in condition 2 to **any seven whole branches**. There is also a version with **one** chosen branch $A$. Use condition 2 just at its 56 centers, require $\lambda\le57$ at edges incident to $A$, and impose the two weaker bounds
$$
   \mu(x,x')\le m\quad(x,x'\in A,\ x\ne x'),\qquad
   \lambda(y,z)<104-m\quad(y,z\notin A).
$$
Any $12\le m\le46$ works. For example, one may take 12 and allow 91 off the anchor, or take 46 and allow 57. The proof needs the latter edge bound only for edges outside $A$ with at least two common neighbors in $A$.

These criteria have no unknown lines, parallel classes or internal tables in their hypotheses. The forbidden star uses six leaves. The upper bound on $\lambda$ excludes an edge with 58 distinct common neighbors. No lower bound on $\lambda$ is needed.

## Why these tests are necessary

In a completed graph every edge belongs to one line, the set of exterior neighbors of its erased midpoint. The four lines at a leaf cover its neighborhood, excluding every induced five-tip star. For an edge there are 51 common neighbors on the line. Each further one uses a line from the other three classes at each end, of **different** classes from each other. Two lines meet at most once. Thus there are at most $3\cdot2=6$ more. The same argument for a nonedge gives $\mu\le4\cdot3=12$.

## A local lemma with no nonedge bound

Fix a tested center $x$. The local graph on its neighbors has 52 independent groups of size four, indexed by branches. Each vertex there has degree at most 57. In a group $C$ name the four members $c_1,\ldots,c_4$. Say that a vertex **selects** $c_i$ if it has just that one neighbor in $C$. Count $c_i$ itself as selecting $c_i$.

* Every vertex outside $C$ has a neighbor in $C$, since otherwise it and $C$ are the five tips.
* All selectors of any $c_i$ form a clique. Two nonadjacent outside selectors together with the other three members of $C$ would be the five tips.

Conversely these two tests at every group exclude exactly the restricted stars. Each vertex spends at least 51 of its 57 edges reaching every other group, so it makes multiple contacts in at most six groups.

Choose one group $B$. Write $G_i$ for the selectors of $b_i$, which are disjoint cliques. There are at most 24 vertices outside their union, by adding the six excess contacts of each member of $B$. Call a group clean when all four of its members are in this union. At least 28 groups, including $B$, are clean. Each clean group has exactly one member of each $G_i$, which we name $c_i$ in that group. Each $G_i$ has size at most 52. It also has size at least 34 since its other three counterparts cover at most $3\cdot52$ of the at least 184 selectors.

Consider a remaining vertex $y$ with $k=2,3,4$ contacts in $B$. Its group uses at least $k-1$ of the 24 excess contacts. Each other group that is not clean uses at least one. Thus there are at least $25+k$ clean groups **other than** $B$.

In any such group $C$, the edges between $B$ and $C$ are precisely the four matches $b_i c_i$. In particular $b_i$ selects $c_i$. If $y$ selects $c_i$, the selector clique at $C$ forces $y$ adjacent to $b_i$. Its possible indices are therefore confined to its **$k$ actual contacts** in $B$. Since $y$ spends $k-1$ of its own six excess contacts at $B$, it makes at least
$$
              25+k-(7-k)=18+2k>6k
$$
unique selections in these clean groups. One index $i$ occurs at least seven times. Every $z\in G_i$ makes at most six multiple contacts, and in every clean group it either is $c_i$ or contacts $c_i$. Hence $y$ and $z$ select the same member of some group. They are adjacent.

Now $y$ is adjacent to every member of $G_i$. On every clean group where $y$ makes a unique selection it must therefore choose index $i$. This proves uniqueness and assigns $y$ to $i$. Two remaining vertices assigned to $i$ are adjacent too, since among the at least 27 clean groups other than $B$, at most ten can be spoiled by their multiple contacts. The four resulting cliques each have exactly 52 members by independence within groups and total size 208. Including $x$ gives four 53-cliques.

There is a smaller adaptive test. Require the coverage condition at all groups, and the selector clique test first at $B$. Then use any $8+5k_{\max}$ clean groups other than $B$, where $k_{\max}$ is the largest multiplicity of any remaining vertex at $B$. If there are no remaining vertices, stop. There are enough such groups even at $k_{\max}=4$. Indeed for a vertex with $k$ contacts this gives at least $8+5k-(7-k)=6k+1$ unique selections. For the last comparison of assigned vertices there are at least 18 tested clean groups. Thus at most **29 of 52** groups at each center need selector clique tests.

## Why local answers agree

Each neighbor of a tested center has at least 51 of its at most 57 local neighbors in its own clique. Any local clique using more than one of the four parts has size at most 12. In fact for a part of size $s$ used by the clique and total size $t$, one has $t-s\le6$, and one can take $s\le t/2$. Thus a 53-clique through a tested center must be one of the four recovered there.

For seven tested branches take one as $A$. Collect all $56\cdot4$ lines at the centers of $A$. Two different lines cannot share a tested vertex and a second vertex by the preceding uniqueness. If two lines share at least two vertices $y,z$, their intersection has size at least $104-\lambda(y,z)\ge47$, by counting their union away from $y,z$. Such an intersection cannot avoid seven whole branches, since only 46 others exist. This excludes all repeated pairs.

In the one-branch version two lines through different centers $x,x'$ of $A$ have at most $m$ common members, all common neighbors of the centers. Sharing an edge $yz$ would give $\lambda(y,z)\ge104-m$, excluded. The four lines at any one center already intersect just there.

In both versions each of the 224 lines uses one point per branch and the lines share no edges. Their edge count is exactly $224\binom{53}{2}=2968\cdot208/2$. They partition $M$. Apply [the uncolored theorem](COLOR.md) to recover the internal adjacency and parallel classes and complete the graph.

## Why the three-tip comparison matters

A local counterexample to using only coverage consists of four disjoint 52-cliques, with one member of each in each group. Transpose two matching destinations between groups 0 and 1. Every vertex still has degree 51 and exactly one neighbor in each other group. With group $i$ labelled $4i,\ldots,4i+3$, swap the images of 0 and 1. Then $0,4,9,10,11$ are independent. The first two select the same vertex 8 in group 2 and fail the selector test. This is a local graph example, with no claim that it arises from a candidate exterior. The missing information is whether the unique contacts chosen at a third group agree with the direct pair.

Run `python3 -B check_stars.py | diff -u check_stars.out -`. The two positive controls use all 52 choices of base group in the four-clique example before the swap and in its degree-57 variant with complete joins between cyclically neighboring groups. The latter reaches the 29-test branch of the procedure. The [output](check_stars.out) also checks the thresholds in [two-line propagation](TWO.md) and the arithmetic for [closed sets](FIELD.md).
