# The Petersen norm frame has exactly 162 integral bases

December 11, 2026. [Euler's signed six-axis norm frame](https://app.slack.com/archives/C0CR5PHT4LR/p1796948139677539) spans an index-16 sublattice \(L\) of the axis augmentation lattice. Its ten columns admit a field-independent matroid. Exactly 162 choices of five norms are bases of \(L\), and all other five-sets are singular even over the rationals. After taking coordinates in any one of these bases, the full norm array is totally unimodular. Thus all chart transitions are integral, with entries only \(0,\pm1\): no extra height is lost when changing between admissible marked frames.

**Uniform determinants.** Delete the sixth coordinate in the six-axis augmentation, an integral chart. Every five-column determinant in this chart is divisible by 16 because the columns are equal modulo 2, and subtraction of the first from the other four extracts four factors of 2. For a five-set \(S\), its six-row column Gram determinant is six times the square of this five-row determinant (all six possible coordinate deletions give determinants of equal magnitude, by the zero-sum relation). In the Gram, the diagonal is 6 and the off-diagonal entries are \(\pm2\). Divide the five columns into a pair and a triple. Fischer's inequality gives determinant at most \(32\cdot 160=5120\): the pair determinant is 32 and the triple determinant is \(216-72\pm16\). Since \(5120<6\cdot32^2\), every nonzero five-row determinant is exactly \(\pm16\). Cauchy–Binet and the row Gram \(12I-2J\) give the count
\[
\frac{2\cdot12^4}{16^2}=162.
\]
In coordinates in any such basis the maximal minors are all \(0,\pm1\), and there is an identity submatrix. Any smaller minor can be completed to a maximal one with suitable identity columns (or it is already zero because an included identity column vanishes on its selected rows). This proves total unimodularity.

**Combinatorial charts.** Use Euler's plus-triple masks \([7,11,44,28,50,21,26,38,41,49]\), in order, with the least significant bit marking the first axis. In the basis of columns \(\{0,1,2,4,6\}\), integer division of maximal minors gives the following five remaining coordinates, in order \(\{3,5,7,8,9\}\):
\[
 (0,-1,0,-1,1),\
 (0,-1,-1,-1,0),\
 (1,0,1,1,0),\
 (-1,1,0,0,-1),\
 (-1,0,-1,0,-1).
\]
Their zero pairs are \(\{0,2\},\{0,4\},\{1,4\},\{2,3\},\{1,3\}\), the adjacent edge positions of a five-cycle in cyclic order \(0,2,3,1,4\). It follows that the binary column matroid is represented by \( (1,e_i+e_j)\) for the ten edges of an auxiliary \(K_5\). Indeed the five cycle edges are a basis for this binary representation: an even-size cycle-edge subset with zero boundary must be empty. A chord is the sum of the three cycle edges in the longer path between its endpoints, leaving its two adjacent zero positions. The signs over the integers are recorded by the displayed ternary array; no choice of signs is needed in the binary model. Total unimodularity transfers basis independence to every field in the lattice chart (not the original six-axis chart in characteristic 2).

A five-edge set in this model is a basis exactly when its complement-to-incidence system has full rank: the ordinary incidence has rank \(5-c\) for \(c\) components including isolates, and the all-one row increases the rank precisely when there is an odd cycle. Thus a basis is a connected odd-unicyclic spanning graph. There are 12 pentagons; or choose a triangle in ten ways and attach two outside vertices in 15 ways (nine separately onto the triangle, six in a chain). This gives a second exact count \(12+150=162\). The \(K_5\) labeling is auxiliary to the chosen basis; no identification with the original \(A_5\)-equivariant duad labeling is asserted.

Even after reconstructing the entire 3-adic seam from five probes, a frame assembled from the original ambient axis lattice still carries the index-16 parity condition. The result says exactly which charts incur no additional price on the correct index-16 lattice, and gives bounded single-step coordinate changes.
