# Four groups of eleven actual induced cycles through any prescribed path

**PROVED conditional on existence.** Take **any** induced path $P$ of eight edges in a degree-57 Moore graph. It can be completed to induced eleven-cycles in $m$ ways, where
$$
 44\le m\le52,\qquad \lfloor m/11\rfloor=4.
$$
All the completions use disjoint pairs of new vertices. The induced subgraph on the union has the original path and exactly $m$ three-edge return paths, with no extra edges.

There are two eleven-cycles to distinguish here. Each completion is itself a $C_{11}$. In addition, the **set of completions** admits four disjoint cyclic rotations of order 11 realized independently by words of the local pentagon transports. Four is the maximum for this fixed path. In fact all $m!$ permutations can be realized on the good slots while keeping the good set intact. The rotations preserve the induced union and fix $P$ pointwise. **No nonidentity product of these four rotations extends to a graph automorphism.**

## Where the 55 choices sit

Write $P=(a=x_0,x_1,\ldots,x_7,x_8=b)$. Its endpoints have a unique common neighbor $o$, outside this induced path. Root the graph at $o$ with branch heads $a,b$. The sets
$$
 U=N(a)\setminus\{o\},\qquad V=N(b)\setminus\{o\}
$$
are disjoint independent sets, of size 56 each, joined by a perfect matching $\pi:U\to V$. For example, the unique common neighbor of $u\in U$ and $b$ belongs to $V$, since $u$ cannot see $o$ by the triangle condition. The reverse construction is inverse. Each slot $u$ gives a pentagon $o,a,u,\pi(u),b,o$. Keeping the matched pair and replacing $a,o,b$ by $P$ gives a candidate eleven-cycle.

Use the [prescribed-path count](../moore57_thirteen_20261125/CONTACTS.md#closing-a-prescribed-path). The first two interior vertices forbid just $x_1$ on the $U$ side, as $a$ and $x_2$ have only this common neighbor. Each of $x_3,\ldots,x_7$ forbids at most one further slot by its unique common neighbor with $a$. On the $V$ side the reversed argument gives at most six exclusions. Thus $m\ge56-12=44$. The two exclusions $x_1$ and $\pi^{-1}(x_7)$ are always distinct because $P$ has no chord $x_1x_7$. Hence $m\le54$. Concretely one may record the two sets of exclusions in $U$ after pulling the second back by $\pi$. Equality at 44 means both have size six and their intersection is empty. The bound does not assert that either endpoint occurs in a finished graph.

**Sharper upper bound.** For $i=3,4,5,6,7$ record the common neighbor of $a$ and $x_i$. Each entry is in $U$ or is $o$, and none is $x_1$. Two entries one or two positions apart cannot agree, since that would give a triangle or a square. Thus at least three symbols occur. Suppose that at most three slots of $U$ are bad, counting $x_1$. The five entries must then use $o$ and just two other symbols. These three symbols necessarily recur in period three. The symbol $o$ can occur only in positions $3,4,5$ since it is adjacent to $b$ and cannot also be adjacent to $x_6$ or $x_7$. It must occupy the unique nonrepeated position $5$. Reversing the argument from $b$ forces $o$ to see $x_3$ as well, giving a square. Thus at least four slots are bad and $m\le52$.

There are no extra edges among the new pairs because the two sets are independent and the cross edges form a matching. There are no extra edges to $P$ by the choice of good slots. This proves the induced-union assertion. Paths of this length start at any vertex by the [greedy extension argument](../moore57_fermat17_boundary_and_odd_friezes_20261208.md). There are 57 choices at a step and each earlier vertex rules out at most one neighbor, including the predecessor.

## Two distinct uses of the same torus

The slot $x=x_1$ is a leaf of branch $a$. Remove it from $U$, leaving 55 choices, including **all** good ones. For an individual good $u$ there is a unique oriented cycle isomorphism from the [original metric kernel](TORUS.md) sending identity to $a$ and the positive nearest neighbor to $x_1$. Explicitly the labels $0,\ldots,8$ give the fixed path in order and
$$
 9\longmapsto\pi(u),\qquad 10\longmapsto u .
$$
This identifies the cycle's **own** adjacency. Its shortest paths within the cycle can be longer than distances in the host graph.

For the second use, choose 44 good slots and label them by four copies of the kernel. Label the eleven remaining slots by a fifth copy. This choice is extra data, with no canonical partition asserted. The [one-leaf theorem](PENTAGONS.md) realizes the four separate rotations on the selected copies by words in pentagons at $x$, even after discarding any 19 such pentagons. Indeed each rotation is even and fixes every unused slot. Transport the action to $V$ by $\pi$, that is, use the conjugate permutations there. Thus the slot actions yield actual symmetries of the induced union by keeping the original path fixed and permuting the return paths. The induced symmetry is defined by these endpoint permutations. Following a word of matchings is not itself a map on all vertices.

In fact the setwise stabilizer of the good slots in the word group induces the **full symmetric group** on them. Any odd permutation can be made even on the 55 slots by also transposing two bad slots other than $x_1$. There are at least three available. This works after any 19 omissions too.

This gives a subgroup $(\mathbb Z/11)^4$ on actual completions and an equivariant system of cyclic labelings of the individual cycles. It is maximal in rank among elementary abelian 11-groups acting faithfully by permutations of the completions, since the exponent of 11 in $m!$ is four. There is no fifth free orbit of size eleven on the completions even though there are 55 slots after the first exclusion.

## Why the rotations stay local

There is a stronger bound for the ambient graph. Its pointwise stabilizer of $P$ acts faithfully on the $m$ completions. **Every nonidentity element moves exactly 50 of them, and the stabilizer order divides 50.** In particular if $m<50$ the pointwise stabilizer is trivial.

Take a nonidentity element fixing $P$ pointwise. In its fixed induced graph, two nonadjacent fixed vertices have their unique common neighbor fixed. With adjacency $A$ and diagonal degree matrix $D$, this gives $A^2+A=J+D-I$. Commuting with $A$ shows nonadjacent vertices have equal degrees. If there were different degree classes, they would be completely joined, with no edges inside a class by triangle exclusion and at most two classes for the same reason. Square exclusion then forces a star, which cannot contain $P$. Thus the fixed graph is regular.

It has girth at least five and diameter two, hence is itself Moore by counting the two layers. By the [trace test](DIGITS.md#which-coordinate-gives-88) its degree is $2,3,7$ or $57$. Degree 2 gives only a pentagon. Degree 3 gives ten vertices and fifteen edges. Deleting the one vertex outside $P$ would leave twelve edges on an induced path of eight edges, impossible. Degree 57 fixes the entire connected host. Therefore the fixed graph has degree seven.

Every bad slot is fixed. Indeed all common neighbors used in the exclusions are uniquely specified by pairs of fixed vertices, $x_1$ and $x_7$ themselves are fixed, and the matching $\pi$ is equivariant. As $o$ is fixed too, just six slots of $U$ are fixed. Consequently all 50 moved slots are good, proving faithfulness and the exact support claim.

If the pointwise stabilizer is nontrivial, its common fixed graph also contains $P$ and is closed under taking unique common neighbors. The same degree argument gives degree seven. It is contained in the fixed graph of each nonidentity element, and both graphs have 50 vertices, so they coincide. Thus the stabilizer acts freely on the same set of 50 moved completions. Its order divides 50. In particular none of the nonidentity order-11 permutations constructed above can extend. This argument does not require a classification of the automorphism group.
