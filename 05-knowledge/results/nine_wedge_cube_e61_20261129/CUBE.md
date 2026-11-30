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

The unrestricted ten-site search and absolute exponent-61 crossing remain open here. The nine-site obstruction concerns physical Hamiltonian path counts. The disjoint-wedge terms of the earlier mean describe averages over many tournaments, so their positive coefficients can coexist with triangle-free graphs of compatible moves at every individual bottom.
