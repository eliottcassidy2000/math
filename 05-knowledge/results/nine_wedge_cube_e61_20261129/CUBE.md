# The 76 physical gain-two squares at order nine

**FINITE-EXACT.** No tournament on nine vertices supports three physical arc reversals adding exactly two Hamiltonian paths independently. In fact, no three upward unit moves from a common bottom even give all three required two-dimensional bottom faces. This excludes every nine-site lift of the [120 signed pentagon squares](../hyperelliptic_kernel_catalan_20261129/WEDGES.md), whether or not the five-site counts shift on extension and regardless of where the third arc lies. The preceding unrestricted search through order eight already excluded additive three-arc cubes with two small gaps. [Prior order-eight results, Wave 41 §3](../chanpak_waves_20261113/README.md)

For a tournament \(T\), let \(T^S\) reverse the physical arcs in \(S\). Put \(h=H(T)\), the number of directed Hamiltonian orders. Make a graph whose vertices are the arcs \(e\) satisfying \(H(T^e)=h+2\), joining \(e,f\) if \(H(T^{ef})=h+4\). This graph is triangle-free for **every** tournament at order nine. Moreover, for every edge of this graph and every other arc \(g\), put
\[
 D=(H(T^{S\cup\{g\}})-H(T^S))_{S=\varnothing,e,f,ef}.
\]
At most two entries of \(D\) equal two. The minimum of \(\sum_i|D_i-2|\) is four. For example, the transitive tournament on \(0<\cdots<8\), with \(e=02, f=13, g=03\), gives \((4,2,2,0)\). The only constant \(D\) that occurs is zero. Thus allowing a larger independent gain in the third direction cannot extend any of the nine-site squares either.

These numbers count moves and pairs of arcs on one labeled representative of each possible bottom isomorphism class. There is no quotient of arcs by the automorphism group of that representative.

| Order | Bottom classes | Individual upward gain-two arcs | Upward squares | Triangles in all the graphs above |
|---:|---:|---:|---:|---:|
| 5 | 12 | 23 | 3 | 0 |
| 6 | 56 | 66 | 7 | 0 |
| 7 | 456 | 298 | 14 | 0 |
| 8 | 6,880 | 2,014 | 32 | 0 |
| 9 | 191,536 | 23,661 | 76 | 0 |

The three at five and the 120 in the marked pentagon count different objects. At five, two squares lie at the transitive representative and one at the eleven-path representative. The previous marking allows all labeled bottom words satisfying the signature-direction condition.

The strongest positive examples immediately adjacent to a power of two occur at \(h=2047=2^{11}-1\). Two marked squares have counts \((2047,2049,2049,2051)\). One has strict upper triangle (row order, one means the lower label wins)
`110111011110110111011111001111111111`.
Its arcs are \(02\) and \(47\), the zero-based upper-triangle slots 1 and 28 when labels start at zero. The second square is in the receipt. Thus two physical incipient flips realize the exact 2048 crossing on the same lower tournament and commute at the next corner. The reflected-word construction already gave a [single 2048 crossing](../chanpak_reflected_converse_20261129/PENTAGON.md). [The 76 words and their arc pairs](cube_search_receipt.txt)

## Why the count is exhaustive

Generate an isomorphism representative for each bottom with `gentourng`. Calculating \(H\) only at local physical neighbors requires fast access to arbitrary labeled words. Fix a split into five and \(m=n-5\) vertices and quotient the internal orientations on each side by relabeling, while applying the same permutations to the \(5m\) crossing bits. At nine, this gives 12 times 4 pairs of internal types. For each pair tabulate \(H\) at every crossing orientation. [McKay and Piperno, *Practical Graph Isomorphism II*](https://doi.org/10.1016/j.jsc.2013.09.003)

To build one table, loop over the \(n!\) linear vertex orders. Discard an order contradicted by either internal tournament. Let \(A\) be the crossing arcs it uses and \(B\subseteq A\) those it requires reversed. Its indicator on a crossing word \(x\) has Walsh coefficient
\[
   2^{-|A|}(-1)^{|B\cap S|}\quad(S\subseteq A)
\]
and has zero coefficient elsewhere. Sum coefficients scaled by \(2^{n-1}\), apply the ordinary unnormalized Walsh transform, and divide by the scale. Each table entry then counts the directed orders exactly. The program checks exact divisibility, oddness, positivity and the storage bound before compacting each entry. For each bottom word, it checks every arc with gain two, every compatible pair among those arcs, and every third physical arc. [Census implementation](cube_search.cpp)

With C++17 and nauty's tournament generator on the path, run from this directory:

```sh
c++ -std=c++17 -O3 cube_search.cpp -o /tmp/nine-wedge-census
gentourng -q 9 | /tmp/nine-wedge-census 9 > /tmp/nine-wedge-receipt
diff cube_search_receipt.txt /tmp/nine-wedge-receipt
```

A different nauty release can label representatives differently. In that case compare the summary counts, then use the same generated receipt for the extension test.

## All one-vertex extensions of these 76 squares

**FINITE-EXACT.** There are 38,912 contact words, 512 for each of the 76 marked bottoms. Exactly **272** preserve the two gain-two directions, allowing any absolute bottom height. No retained square has a third independent gain-two arc among the 43 other physical arcs of its ten-site tournament.

There are **26** squares with a strongly connected nine-site bottom, including the two 2047 squares. For every one of those, precisely two contact words preserve the square. They add a global source or a global sink. Across all 272 retained words, exactly **six** change the bottom count, always from 1 to 11. All six start at the transitive bottom. Thus a ten-site cube, should one exist, cannot have a two-dimensional face whose directions and gains survive in a common nine-site deletion retaining those two arcs.

There is an independent way to reproduce this calculation. For every nonempty old vertex set \(A\), tabulate the number \(E(A,i)\) of directed orders of \(A\) ending at \(i\), and the analogous starting count \(F(A,i)\), using endpoint deletion. Write \(x_i=1\) if \(i\) beats the added vertex. Decomposing a path at that vertex gives, for old vertex set \(V\),
\[
 H(T+x)=\sum_i \bigl(x_i E(V,i)+(1-x_i)F(V,i)\bigr)
 +\sum_{\varnothing\ne A\subsetneq V}\ 
   \sum_{i\in A,j\notin A} E(A,i)F(V\setminus A,j)x_i(1-x_j).
\]
This quadratic polynomial gives every extension count. At its two constant contact words it recovers \(H(T)\). Evaluate it separately for the four corners and for old-arc neighbors when seeking the third direction. A new-vertex arc flip just toggles one contact bit. [Extension implementation](cube_search_lift.cpp)

```sh
c++ -std=c++17 -O3 cube_search_lift.cpp -o /tmp/nine-wedge-lift
/tmp/nine-wedge-lift < cube_search_receipt.txt
```

## The unrestricted obstruction at ten

**FINITE-EXACT.** Over all ten-vertex tournaments, no gain-two square has a parallel gain-two square across an independent physical arc with a constant nonzero gain. In particular there is no compatible three-dimensional gain-two cube at order ten. This strengthens the one-vertex extension test to every ten-site bottom. The [incident-arc mixed difference](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md) is strictly nonzero, since the one-apex cut form has a positive weight for every pair. Hence two independently additive physical arcs are necessarily disjoint. This makes the ten-site calculation feasible without generating every ten-vertex tournament isomorphism class.

Root the two gain-two arcs at \(01,23\). The group on the four endpoints preserving their unordered matching has order eight. The 64 orientations of the induced four vertices give eight types as a marked matching. Independently choose one of the 56 six-site tournaments up to isomorphism for the complement. Every one of the \(2^{24}\) contacts is allowed for each pair of types. For each of the **7,516,192,768** assignments the four corner heights are given by the same exact Walsh tables as above, with the four-site and six-site parts fixed. Arithmetic stays within signed 32 bits since the absolute contribution of any one order to any intermediate Walsh entry is at most \(2^9\), and \(10!2^9<2^{31}\). The program checks the final heights before storing them in 16-bit cells. The table memory is reused at every six-site type.

Exactly **250** rooted-square records survive. A third independent arc must lie in the remaining six, by the incident-arc result applied on both faces. Flip each of their 15 arcs and return the new six-site part to its representative, applying the same permutation to the crossing word. None of the resulting records is a square at a different bottom height. The equivalence to a constant third gain follows by subtracting the two translated lists \((h,h+2,h+2,h+4)\). [Exhaustive matching calculation](cube_search_matching.cpp) · [Ten-site rooted representatives](cube_search_ten_receipt.txt)

The 250 records represent **168 distinct marked pairs on 162 bottom isomorphism representatives** in the same counting convention as the 76 at nine. On every one of these squares, re-evaluating all possible third arcs gives at most two correct gains among its four corners. The minimum sum of the four absolute errors is four, again attained by the transitive example. In particular the graph of upward gain-two directions at **every** ten-site bottom is triangle-free already at the three lower two-dimensional faces. These results use the independent endpoint dynamic program in the lift implementation.

To deduplicate, canonically order the vertices by repeated color refinement and exhaustively minimize the upper-triangle word within its stable cells. Keep every image of the pair attaining this minimum. As a direct consistency check, running the independent matching calculation at nine gives 114 rooted records, and deduplication recovers precisely the same 76 marked pairs on the same 71 canonical lower classes as the unrestricted nine-site search. [Canonical marked-pair calculation](cube_search_orbits.py)

```sh
c++ -std=c++17 -O3 cube_search_matching.cpp -o /tmp/matching-wedge-census
/tmp/matching-wedge-census 10 > /tmp/ten-census
diff cube_search_ten_receipt.txt /tmp/ten-census
python3 cube_search_orbits.py /tmp/ten-census > /tmp/ten-wedge-pairs
/tmp/nine-wedge-lift < /tmp/ten-wedge-pairs
```

**FINITE-EXACT at eleven with a retained ten-site face.** The 168 ten-site squares have **172,032** one-vertex contact words, of which **609** retain both gain-two directions. None of the 609 admits a third independent gain-two physical arc. Only seven contacts change the absolute height, always \(1\to11\). All **48** squares on a strongly connected ten-site bottom force the new vertex to be a global source or sink. The optional flag `--words` on the lift program prints all surviving contact words. These results leave open cubes at eleven for which no two-dimensional face survives with its gains on deleting any unmarked vertex. The absolute exponent-61 crossing remains open.

The disjoint-wedge terms of the earlier mean count Hamiltonian orders over many tournaments. Their positive coefficients coexist with physical incompatibility at every individual nine- and ten-site bottom.

Even allowing arbitrary extra vertices, a third independent unit correction can never cross 2,048. Every physical three-cube has bottom height above 2,047 by the [strong-corner reduction and absolute search](ACTIVE-CORE.md).
