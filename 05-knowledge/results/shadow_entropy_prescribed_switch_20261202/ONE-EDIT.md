# Exactly how many circular arc edits does the sevenfold need?

**PROVED with finite-exact lemmas.** Among all locally transitive tournaments of any order, the minimum number of arc reversals needed to obtain a tournament with $N=458759=7\cdot65537$ Hamiltonian paths is **two**. If all reversed arcs must meet one designated vertex, the minimum is **four**. Both minima are attained by actual consecutive $-17$ shadow windows modulo 65537, on 13 and 16 vertices respectively. No constraint is imposed on the final tournament. In particular even a single edit allowed to leave the circular class fails at every order.

The two-edit upper bound comes from displacement 39 and two disjoint pairs of observation times. Its explicit adjacency and both orders of intervention appear in [the literal two-edit witness](DISTANCE.md). The remainder proves the two lower bounds and the four-edit upper bound.

## Cutting at the edited vertex

Fix a locally transitive parent $T$ and a marked site $x$. Delete $x$ to obtain $D$. All edits incident to $x$ amount to changing a subset $Q$ of $V(D)$, the vertices beaten by $x$. Both $D$ and the original parent are circular. A path on an induced subtournament injects into spanning paths of any larger tournament: insert each missing vertex just before the first vertex on the path that it beats, or at the end if there is none. Deleting the inserted vertices recovers the input. Consequently every prospective landing must satisfy $H(D)\le N$.

For nontransitive $D$ the [sharp circular height bound and independent recurrences](CIRCULAR-HEIGHTS.md) leave exactly 526 isomorphism types, of orders at most 20. Keep the whole orientation of each type. To enumerate its circular extensions, fix one label as anchor and switch its in-neighbors to make it the first site of a transitive order. In this order the orientation is specified by order and one bit per vertex. Inserting $x$ in any of the $|D|$ gaps after the anchor and choosing its bit gives all $2|D|$ circular extensions. Conversely normalization of any circular extension at the same anchor restricts to this fixed order and these bits on $D$. Labels need never be guessed. [Signed-order reconstruction](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

Write $S_j(I),E_i(I)$ for spanning paths in $D[I]$ starting at $j$ or ending at $i$. Define
$$
 B_{ij}=\sum_{I\ni i,\ j\notin I}E_i(I)S_j(D-I).
$$
Deleting $x$ from a path leaves one path if $x$ was an endpoint and an ordered pair of nonempty paths otherwise. Therefore the height with out-neighborhood $Q$ is
$$
 h(Q)=\sum_{j\in Q} S_j(D)+\sum_{i\notin Q}E_i(D)
       +\sum_{i\notin Q,\ j\in Q}B_{ij}.
$$
This formula is quadratic in the membership bits of $Q$. Its coefficient at the product of bits $i,j$ is $-(B_{ij}+B_{ji})$. Each term is calculated once per deletion type. No full switched graph needs to be generated in the census. At target ceiling $N$, each endpoint subtotal on an induced set is at most $N$ by path insertion, and all products in the boundary sum together are at most $2^{20}N^2$. The program uses exact integer arithmetic in this range.

For a one-arc query, toggle each single bit of each circular extension. The 526 deletion types give **162,582** marked tests, with **zero** hits. This counts marked tests allowing repeated isomorphism types of full parents. To minimize the total incident cost, evaluate $h(Q)$ for all bit vectors on each deletion type and take the least Hamming distance to its $2|D|$ circular placements. Two pairs of deletion type and apex bit vector reach the target in this compressed census. The least distance is four.

## Accounting for transitive deletions at unbounded order

Suppose $D$ is transitive in the order $0,\ldots,m-1$. If its first site is outside $Q$, that site is a source in the landing board. If its last site is in $Q$, that site is a sink. Deleting either preserves the landing height, preserves circularity of the induced parent, and only removes edits. Repeat until the body begins in $Q$ and ends outside it. Reaching an empty or singleton body would give a height of one.

Now the boundary coefficient from the last body site to the first is $2^{m-2}$. In an ordered two-path cover, place the last site at the end of the first path and the first site at the beginning of the second. Assign every intermediate site independently to either path; its increasing order is forced. Every such cover contributes at the apex. Hence $2^{m-2}\le N$, so $m\le20$. All transitive bodies of orders 2 through 20 are included in the unrestricted orientation check. None adds a target orientation. This reduction covers arbitrarily many forced exterior sites and justifies the global minimum.

## A logarithmic bound for other prescribed targets

**PROVED.** Let $N\ge3$ and $L=\lfloor\log_2(N-1)\rfloor$. Whenever $N$ can be reached from some circular parent with at most $k$ reversals incident to a single designated site, it can be reached under the same budget on at most $L+3$ sites. If $D$ is nontransitive use its sharp height bound $2^{|D|-2}+1\le N$. If $D$ is transitive, the reduced configuration above contributes both endpoint paths in addition to the $2^{m-2}$ interior paths. The bound applies to the minimum edit problem; trimming a forced site can change the parent's initial height.

A more general form uses a vertex cover of the reversed arcs. Suppose a circular parent can reach $N$ using at most $k$ reversals, all touching a set of $t$ sites. For $t\ge1$ it has a witness under those same upper bounds with at most
$$
                  \max\{t+L+2,\ (2t+1)L+3t\}
$$
sites. In particular take $t=k$ for arbitrary $k\ge1$. This is an exact finite decision bound for each fixed edit budget and each prescribed landing. The bound concerns existence and does not require strong parents or strong landings.

**Proof.** The strongly connected components of a tournament form a linear order. A spanning path is a concatenation of one spanning path per component, so removing all singleton components preserves $N$. Make the same deletions in the circular parent. The number of edited pairs and the size of their cover can only decrease. Let $B$ be the remaining landing and $D$ the result of removing the surviving cover sites. Then $D$ is circular and $H(D)\le N$. A nontransitive $D$ already gives the first bound. Empty $D$ is immediate.

Otherwise order $D$ transitively. For each cover site $x$, record the bit 1 at a body site beaten by $x$ and 0 at a site beating $x$. If the first 1 is at $a$ and the last 0 at $b>a$, its exceptional interval $[a,b]$ has at most $L+2$ sites. Indeed the subtournament on $x$ and that interval has at least $2^{b-a-1}+2$ paths by the endpoint construction above. If the row is monotone $0^*1^*$, use the gap at its transition as a divider, allowing an exterior gap for a constant row. Outside the union of these at most $t$ intervals or dividers lie at most $t+1$ consecutive pieces. Each is a transitive homogeneous block of $B$: all cover sites face it uniformly and so do all other body sites.

Every vertex of $B$ lies in a nontrivial strong component, hence in a directed triangle. For the latter fact, if no out-neighbor of a vertex beats any of its in-neighbors in that component, it cannot reach any in-neighbor. A triangle through a vertex of one homogeneous piece uses two vertices outside the piece. With the whole piece those two vertices form an induced cyclic triangle inflated to $(g,1,1)$, where $g$ is the piece size. Its height $2^g+1$ is at most $N$, so $g\le L$. Counting the cover sites, the interval sites, and the remaining pieces gives $t+t(L+2)+(t+1)L$. The same argument bounds any tournament of height $N$ with no singleton strong components that becomes circular on deletion of $t$ sites.

## A literal 16-site witness at the marked minimum

Take the 16 chronological returns with displacement 2951. Mark observation 7. The other fifteen form a cyclic triangle with transitive block sizes $(11,3,1)$. In block order their chronological labels are
$$
 (8,3,9,11,4,15,1,10,5,6,14)\ ;\ (0,13,2)\ ;\ (12).
$$
In that indexing the apex starts with out-neighbor mask 28672 and finishes at 29800. Their four differing bits are $3,5,6,10$. Reversing the four arcs from the marked pair set in that order gives

| Other chronological endpoint just reversed | Hamiltonian paths |
|---|---:|
| Original circular board | 30,707 |
| 11 | 378,515 |
| 15 | 518,941 |
| 1 | 589,627 |
| 14 | 458,759 |

The last step is a strict decrease of 130,868. The clock gives the initial board. As on the 13-site witness, the intervening boards are prescribed arc edits. The ordinary entropy table can identify the chronological circular parent up to converse, and reversing a named set of pairs commutes with converse. No separate direction bit is needed to predict this sequence of absolute heights. Direction matters for the independently oriented join used to prescribe products. [Marked join and its calibration](FERMAT.md)

From the packet directory the following commands rebuild the deletion list, perform both exact searches, and check the five literal adjacency matrices independently.

```sh
python3 -B circular_heights.py --shapes > /tmp/fermat-circular-deletions
c++ -O3 -std=c++17 one_edit_inverse.cpp -o /tmp/fermat-circular-edits
/tmp/fermat-circular-edits < /tmp/fermat-circular-deletions
/tmp/fermat-circular-edits --incident-distance < /tmp/fermat-circular-deletions
c++ -O3 -std=c++17 ../chanpak_marked_product_switch_20261202/literal_check.cpp -o /tmp/fermat-literal
python3 -B donor_check.py --four-matrices | /tmp/fermat-literal
```
