# The minimum circular height and the missing sevenfold at every order

**PROVED.** Every strong locally transitive tournament on $n\ge3$ vertices has at least $2^{n-2}+1$ directed Hamilton paths. Up to isomorphism there is a unique minimizer for each $n$.

**FINITE-EXACT, with an all-order bound.** Exactly one locally transitive tournament has height $65\,537$. Its order is 18. No locally transitive tournament, of any order, has height $7\cdot65\,537=458\,759$. In fact the only positive multiple of $65\,537$ at or below this ceiling that occurs is $65\,537$ itself. These conclusions apply to all half-circle tournament representations, including every modulus and sampling rule that yields such a tournament. The prescribed switches in this packet use a join to go beyond this class.

## The cyclic block representation

Write $R_t$ for the regular carousel of odd order $t=2r+1$. Vertex $i$ beats its next $r$ neighbors cyclically. A word $(a_0,\ldots,a_{t-1})$ of positive integers replaces each vertex by a transitive block of that size, with all cross arcs oriented as in $R_t$. These are exactly the nontransitive locally transitive tournaments when $t\ge3$.

One way to see the representation uses the half-circle model for local orders. Place the sites and their antipodes around the circle, marking sites plus and antipodes minus, with all $2n$ points distinct. Antipodal rotation exchanges both signs and permutes their maximal runs. There are $2t$ runs, and the half-turn advances $t$ runs. Since it exchanges signs, $t$ is odd. Each plus run forms a transitive interval. From any vertex in a plus run, the open half-circle ends in its opposite minus run, so the vertex beats all the next $(t-1)/2$ plus runs and loses to the rest. A single plus run gives the transitive class. Conversely clusters of consecutive sites near the vertices of a regular odd polygon realize each word. [Brouwer, *The enumeration of locally transitive tournaments*](https://ir.cwi.nl/pub/6805/6805D.pdf) · [Half-circle coordinates and the rooted switching order](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

The blocks can be recovered without coordinates. Two vertices are **twins** here if every other vertex compares to both in the same direction. Consecutive vertices of a transitive block are twins; a nonconsecutive pair is distinguished by an intermediate vertex. No pair in distinct blocks are twins. Indeed in $R_t$ any arc $i\to i+d$ with $1\le d\le r$ has a third vertex distinguishing its endpoints, for example $i+r+1$. Hence the connected components of the graph of twin pairs are precisely the inflated blocks. In $R_t$ the first out-neighbor $i+1$ is the unique source of the out-neighborhood, so each automorphism is a rotation. Thus two block words are isomorphic exactly when cyclic shifts agree. Reversal can produce a distinct converse and is not used in enumerating isomorphism types.

## Sharp lower bound for a given order

Let $d_v$ be the outdegree of $v$. In a locally transitive tournament every induced subtournament is either transitive or strong. Indeed any nontrivial strong component contains a directed triangle, and an outside component beating or losing to it would have a nontransitive neighborhood. In the circle representation, a strong subset has no semicircle containing it, so its points in angular order give a directed Hamilton cycle. A transitive subset has exactly one source.

In a strong tournament each $d_v\ge1$. Of the $2^{n-1}$ odd subsets, exactly $\sum_v 2^{d_v-1}$ are transitive: fix the source and take an even subset of its transitive out-neighborhood. Every remaining odd subset contributes at least its one angular cycle. The empty packing and the two colors of every such single cycle contribute separately in the odd-cycle formula. Consequently
$$
                    H(T)\ \ge\ 1+2^n-\sum_v2^{d_v}.
$$
This is the odd-size specialization of the strong-subset profile from the Neményi/Moon packet, now used as a bound on ordinary height. [Strong-subset profile](../nemenyi_moon_blue_cuts_20261127/README.md) · [THM-002, odd-cycle packing formula](../../../01-canon/theorems/THM-002-ocf.md)

The sorted degrees of a strong tournament satisfy $\sum_{i\le j} d_i\ge\binom j2+1$ for $1\le j<n$: the chosen $j$ vertices have their internal arcs and at least one outgoing arc. For $n\ge4$ all these partial sums are attained by the sequence consisting of $1,\ldots,n-2$ with an additional $1$ and an additional $n-2$. Its total sum agrees with that of every tournament. It therefore majorizes the degrees of $T$, and strict convexity gives $\sum_v2^{d_v}\le3\cdot2^{n-2}$, with equality only at this degree multiset. For $n=3$ all three degrees are one, giving the same numerical bound.

In the equality case with $n\ge4$ there are two vertices of degree one. A block in an inflated $R_{2r+1}$ beats at least $r$ vertices outside, so $r=1$. In a cyclic triangle of nonempty blocks, the last vertex of a block has degree one exactly when the next block is a singleton; no earlier vertex in a block can have degree one. Thus two blocks are singletons and the third has size $n-2$. Conversely each directed cycle in this example uses both singletons and a nonempty increasing subsequence of the long block. It is odd precisely when the subsequence has odd size. The $2^{n-3}$ choices cannot be packed together, so the height is exactly $1+2^{n-2}$. The directed triangle covers $n=3$. In particular $H\le458\,759$ forces $n\le20$ for every nontransitive circular board.

## Exact all-order enumeration

For a multiplicity vector $a$, including zeros while computing induced boards, let $E_i(a)$ count paths ending in block $i$. If the last maximal run in block $i$ uses exactly $\ell$ vertices, its vertex set has $\binom{a_i}{\ell}$ choices and its internal order is forced. If there are earlier vertices, the preceding block $j$ must beat $i$. Hence
$$
 E_i(a)=\sum_{\ell=1}^{a_i}\binom{a_i}{\ell}
 \left([\,\textstyle\sum_j a_j=\ell\,]+\sum_{j\to i}E_j(a-\ell e_i)\right),
 \qquad H(a)=\sum_i E_i(a).
$$
The replay also computes the same count independently by deleting only the *last vertex*, tracking its position in its block. For a final vertex in block $i$ its predecessors are all vertices of incoming blocks and all earlier vertices of the same block. Every evaluated count, including the rejection boundary, is compared in exact integers.

To grow the search, start at all ones and increase one positive block size at a time. Adding a transitive twin gives an injection on spanning paths by replacing its existing twin with the pair in their forced order. Consequently a word below the ceiling has every positive predecessor below the ceiling, and cyclic canonicalization can prune all other branches. The base counts grow monotonically in odd $t$: deleting vertices $0,r+1$ of $R_{2r+1}$ leaves $R_{2r-1}$ because each remaining vertex loses one outgoing arc. A spanning path extends across any added vertex by inserting it before the first vertex it beats, or at the end if there is none. This gives an injection, so the first base beyond the ceiling ends the search over all $t$.

| Blocks $t$ | Bare carousel height | Types at or below $458\,759$ | Largest order among them |
|---:|---:|---:|---:|
| 3 | 3 | 180 | 20 |
| 5 | 15 | 214 | 15 |
| 7 | 175 | 109 | 13 |
| 9 | 3,267 | 22 | 12 |
| 11 | 93,027 | 1 | 11 |
| 13 | 3,711,175 | 0 | — |

The 526 nontransitive types have 329 distinct heights. Only $(1,1,16)$ reaches a multiple of $65\,537$. The transitive tournaments at arbitrary order all have one spanning path. For direct replay from this directory use the command below. The optional second invocation emits all 526 cyclic words, one per line. The check also enumerates all vertex permutations for the 19 qualifying shapes of orders three through seven. [Exact replay](circular_heights.py)

~~~sh
python3 -B circular_heights.py
python3 -B circular_heights.py --shapes
~~~
