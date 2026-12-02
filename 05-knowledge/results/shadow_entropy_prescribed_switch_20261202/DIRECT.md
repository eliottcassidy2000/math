# A prime addressed by four cuts, and the one-arc boundary of circular shadows

**FINITE-EXACT.** The six-snapshot positive shadow of the $-17$ cycle with displacement $d=3$ has 23 directed Hamiltonian paths. Reversing the pair of sampling times $\{1,4\}$ leaves 17. This is the unique pair attaining 17, and the edited board is another genuine shadow, with displacement 1846. Four whole-site cut entropies certify this transaction among all 32,768 labeled six-site tournaments. Every attainable six-site prime height except 13 and 31 is reachable within one reversal of some shadow. Both exceptions require exactly two. No six-site tournament has height $7p$ for a prime $p$.

**PROVED at all orders.** For a half-circle tournament on $n\ge4$ sites, reversing one arc creates exactly $ab$ forbidden induced four-site configurations, where $a,b$ count the intervening sites on the two arcs of its projective circle. Precisely $n$ flips stay in the class. For $n\ge5$, a board one flip outside the class has either one or three possible repairs. The count of each kind follows below.

## The $23\to17$ intervention

Sites $0,\ldots,5$ are the six consecutive complete-circuit samples of the ordinary positive odd $3x+1$ map. With $q=65537$ and $z=61090$, their residues are $-17+dz^i\bmod q$. Site $i$ beats $j$ exactly when $0<[(dz^j-dz^i)]_q\le32768$. The two positive integer starts for the stated transaction are respectively $55\,340\,232\,221\,128\,654\,831$ and $995\,619\,776\,822\,050\,291\,695$. The replay takes 35 actual odd steps from each. These are two separate positive trajectories sampling boards that differ in one arc. The previously established realization theorem identifies the whole family of 3,840 labeled half-circle boards at this clock. [Return construction and finite realization](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

Given adjacency matrix $A$, a cut reads $e(S)=\operatorname{rk}_2 A_{S,S^c}+\operatorname{rk}_2 A_{S^c,S}$. Encode $S$ by $\sum_{i\in S}2^i$. Across all labeled tournaments, every board with the four readings below has height 23 and reaches 17 by reversing $\{1,4\}$.

| Cut mask | Sites in the cut | Entropy |
|---:|---|---:|
| 10 | 1,3 | 3 |
| 18 | 1,4 | 4 |
| 26 | 1,3,4 | 2 |
| 28 | 2,3,4 | 3 |

Four is the minimum number of raw cut readings at this labeled sample for certifying both heights for the specified pair. Under the promise of a circular shadow, masks 10, 26, 28 alone certify the target height 17, and three is minimum for that output. The lower bounds apply even to the transcript of an adaptive strategy at this sample. In the replay, each incorrect board supplies the set of cuts on which its answers differ from the sample. A certificate must meet every such set. All smaller subsets of the 31 nontrivial complementary cut pairs are exhausted. A directed reading of one calibrated arc distinguishes the board from its converse when the direction itself is required.

Here the old arc is $4\to1$. Seven Hamiltonian paths are lost, and one new path appears. For any tournament, the exact endpoint-product formula for the old-arc usage is
\[
 U(i,j)=\sum_{S\subseteq R} E_i(T[S\cup\{i\}])\,S_j(T[(R\setminus S)\cup\{j\}]),
 \qquad R=V\setminus\{i,j\}.
\]
Here $E_i$ counts paths ending at $i$ and $S_j$ paths starting at $j$. Cutting a path at its consecutive pair $i,j$ gives both factors uniquely. Thus the new height for an old arc $i\to j$ is $H(T)-U(i,j)+U(j,i)$. The induced factors do not use the edited arc. For $d=3$, in bit order $R=(0,2,3,5)$ the old sum has seven nonzero products, all $1\cdot1$, at subset masks $0,1,2,3,8,9,10$. The new sum has one, at mask 15. This directly resolves the lost paths and reverse-direction flow in the given board. Products separated by a marked interface have a further factorization in the [marked connector theorem](../chanpak_endpoint_product_tournament_switch_20261202/README.md).

## All single reversals and their symmetries

The raw tables of the six-site shadows have exactly the board and its converse as their preimages even among unrestricted tournaments. Reversing a specified unordered pair commutes with converse, so every outcome below has an entropy-only address. The reconstructible projective circle is obtained from the angular order after identifying antipodes. Given circle order $0,\ldots,5$, the odd marked set $D$ indicates changes of the lift bit along consecutive edges, with the rule complemented on the wraparound edge. These data recover the board up to converse. [Circle and reconstruction theorem](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

Up to dihedral symmetry the five possible $D$ are displayed by their edge indices, where index $i$ means $\{i,i+1\bmod6\}$. The first five columns give the resulting height for every possible edited pair in this projective indexing. The last two give chronological indexing at two actual displacements. Thus a raw table can be decoded, relabeled to a displayed shape, and queried on any of its 15 pairs. In projective indexing the circle-preserving pairs are $01,12,23,34,45,05$.

| Edited pair | $D=\{0\}$ | $D=\{0,1,2\}$ | $D=\{0,1,3\}$ | $D=\{0,2,4\}$ | $D=\{0,1,2,3,4\}$ | $d=1$ | $d=3$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial height | **1** | **17** | **23** | **45** | **41** | **41** | **23** |
| 01 | 17 | 23 | 23 | 41 | 41 | 33 | 19 |
| 02 | 9 | 9 | 19 | 37 | 33 | 23 | 23 |
| 03 | 5 | 37 | 25 | 29 | 43 | 41 | 33 |
| 04 | 3 | 27 | 33 | 37 | 33 | 33 | 29 |
| 05 | 1 | 17 | 23 | 45 | 41 | 37 | 23 |
| 12 | 1 | 1 | 17 | 45 | 23 | 37 | 23 |
| 13 | 3 | 9 | 9 | 37 | 37 | 33 | 9 |
| 14 | 5 | 15 | 11 | 29 | 33 | 41 | 17 |
| 15 | 9 | 19 | 19 | 37 | 33 | 23 | 11 |
| 23 | 1 | 23 | 23 | 41 | 45 | 33 | 25 |
| 24 | 3 | 19 | 37 | 37 | 37 | 43 | 19 |
| 25 | 5 | 15 | 29 | 29 | 43 | 45 | 33 |
| 34 | 1 | 17 | 41 | 45 | 23 | 41 | 23 |
| 35 | 3 | 27 | 33 | 37 | 33 | 43 | 41 |
| 45 | 1 | 17 | 23 | 41 | 41 | 33 | 37 |

For $d=1$, the nonidentity entropy symmetry is $(0\,1)(2\,5)(3\,4)$. It exchanges the two pairs reaching each of the changed prime heights $23,37,43$. An unlabeled, relabeling-equivariant rule cannot select a unique pair for any of these three targets. The unordered pairs fixed by that symmetry are $01,25,34$, reaching $33,45,41$. For the alternating $D=\{0,2,4\}$, the entropy symmetry group has order six and fixes no unordered pair. For $d=3$ it is trivial. In all five projective columns, in the order displayed, the group sizes are $2,2,1,6,2$. With time labels retained, every entry is addressable.

Among shadows the four readings $(11,6),(14,5),(19,6),(21,6)$ form a shortest certificate for the full converse pair of $d=1$, in (mask, entropy) notation. Among all tournaments the six readings $(3,4),(13,4),(14,5),(21,6),(22,6),(24,2)$ form a shortest certificate. These are certificates for the complete pair, a stronger target than prescribing a single height.

## The exact one-arc shell at every order

Let $\mathcal L_n$ be the locally transitive labeled tournaments. Equivalently these are half-circle tournaments, or tournaments obtained from a transitive order by switching a cut. Their forbidden induced four-site tournaments consist of a directed triangle with a common source or sink. Every failure of local transitivity supplies exactly such a witness by taking a cyclic triangle in a nontransitive in- or out-neighborhood. The circular representation and the source normalization used below follow from the [signed-order characterization](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md).

Fix $T\in\mathcal L_n$ and a pair $u,v$. A four-site subset can become forbidden only if it contains both. On such a subset, anchor one of its other sites $k$. Switch the in-neighbors of $k$ against their complement, making $k$ the source. Since the edited pair avoids $k$, the identical switch applies before and after, and only the $uv$ direction changes. Beforehand the normalized tournament is the transitive order starting at $k$ and following the projective circle. Afterwards it is transitive exactly when $u,v$ are consecutive in the three-site order after $k$. This is equivalent to the pair being adjacent on the induced four-site circle. Thus the forbidden quartets are precisely $\{u,v,x,y\}$ with $x,y$ on opposite open sides of the pair. Their number is $ab$, proving the formula. In particular the fraction of admissible single reversals is $n/\binom n2=2/(n-1)$. For $n\ge6$, the cut reconstruction theorem also supplies $a,b$ from the labeled raw table under the circular promise.

Now suppose $T^{uv}\notin\mathcal L_n$ and $n\ge5$. Any one-arc repair must belong to every forbidden quartet, since any omitted quartet would survive.

- If $a,b\ge2$, the intersection of those vertex sets is exactly $\{u,v\}$. The unique repair undoes the old flip.
- If one side consists of just $w$, the other has at least two sites, so the intersection is $\{u,w,v\}$. All three candidate pairs actually repair. Reversing $uw$ first in $T$ exchanges the adjacent labels’ positions in the normalized transitive order anchored away from the triple, while their lift bits stay attached to their labels. Now $u,v$ are neighbors, so reversing $uv$ also stays circular. The two coordinate reversals commute, proving that $uw$ repairs $T^{uv}$. Exchanging $u,v$ gives the $wv$ repair.

The size of $\mathcal L_n$ is $L_n=(n-1)!\,2^{n-1}$. Anchoring a specified label to become a source chooses the linear order of the other sites and the subset switched with its complement. At $n\ge5$ there are exactly $n$ distance-two pairs on each projective circle. Each resulting external board is reached from three circular boards, while each of the remaining $\binom n2-2n$ nonadjacent pairs reaches a board with a unique circular neighbor. Hence
\[
 \#\{B:\operatorname{dist}(B,\mathcal L_n)=1\}
 = L_n\left(\frac n3+\binom n2-2n\right)
 = L_n\frac{n(3n-13)}6 .
\]
Distance counts unordered-pair reversals. At five, the 384 circular boards and 640 others exhaust all 1,024 tournaments. At six, 11,520 external boards have a unique repair and 7,680 have three.

## Exact distance to the two exceptional six-site primes

The unrestricted six-site height spectrum is
\[
 \{1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45\}.
\]
The one-arc shell has heights $3,5,9,11,15,19,25,27,29,33,37,43$. In particular, if the old board was a shadow then the edited board remains circular exactly when its new height belongs to the five shadow heights. The other 9,728 tournaments are all at exact distance two from the class. Every board of height 13 or 31 is in that layer, with 1,440 labeled boards at each height. From $d=2$ the successive reversals $01,35$ reach 13 through 5. From $d=1$ the reversals $01,24$ reach 31 through 33. The targets $7p$ begin with 14, 21 and 35, all absent even without a shadow requirement. The next possible target is 49, above the maximum 45.

Run [direct_check.py](direct_check.py) with Python 3. It generates the 32,768 displacements, records every labeled shadow, computes Hamiltonian heights by enumerating all 720 path orders and freely orienting their unused pairs, forms the unrestricted cut fibers by binary ranks, and computes two one-reversal neighborhoods. The endpoint terms are checked independently by path permutations on smaller subsets.
