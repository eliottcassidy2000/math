# The signed slab register reconstructs folded distance above six coordinates

Start with the [cubic parity carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md) and [Euler's five-cube slab, Petersen register, and five-step affine tower](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md). Consider the slab of the (2m−1)-cube between total weights m−1 and m. Its hidden coordinate completes a point to the hypersimplex Delta(m,2m). The sign register after pairing opposites has vertices [A]={A,A^c}, where |A|=m, and
```
T([A],[B],[C]) = (-1)^(|A∩B|+|B∩C|+|C∩A|).
```
The sign convention may differ by an overall minus from the Petersen note; this does not affect either symmetry group. Changing a representative multiplies two pair signs by the same (-1)^m, so T is well-defined for both parities.

**Theorem.** For m≥4 this register recovers the folded Johnson distance, its sign-preserving group is exactly S_(2m), and there is no global sign-reversing permutation. In contrast m=3 gives constant zero pair bias, which is why the six-coordinate example can exchange signs. The result concerns this particular signed register, not all possible affine liftings or tournament converse groups.

## A single pair statistic gives back the pair distance

Write d=min(m−|A∩B|,|A∩B|), and choose reps with |A∩B|=m−d. Sum the triple signs over distinct third vertices. The only dependence on C is the parity of |(A symmetric-difference B)∩C|, with 2d marked coordinates. Summing over m-subsets and dividing by two, then removing the two repeated-pair terms each equal to (-1)^m, gives
```
bias(A,B) = (-1)^m [ (1/2) binom(2m,m) binom(m,d)/binom(2m,2d) − 2 ].
```
For the binomial identity, reverse the marking and sampling roles in the double count: the signed overlap sum for a 2d-subset against a fixed m-subset is the coefficient of x^(2d) in (1−x)^m(1+x)^m, hence (-1)^d binom(m,d). Multiply by binom(2m,m)/binom(2m,2d) to restore the originally fixed 2d-set. The extra pair sign is (-1)^(m−d).

The ratio of the positive bracket's binomial factors for adjacent values d,d+1 is (2d+1)/(2m−2d−1), strictly below one throughout the folded distance range. Hence the bias recovers d. At the largest d its leading term is at least binom(m,floor(m/2))/2, hence ≥3 for m≥4. All pair biases are therefore nonzero with the same sign, ruling out reversal. For m=3 the sole distance gives 2−2=0 exactly.

## Recover the coordinate permutations

The distance-one graph has, at a fixed partition A|A^c, neighbors obtained by one exchange of labels across the separator. Since m≥4, between those neighbors folded distance one agrees with adjacency in the m-by-m rook graph: the ordinary distances of these chosen representatives are at most two, and m−1>2. Thus the maximal cliques are the stars indexed by (m−1)-subsets K, consisting of partitions with a side containing K. A local column clique is the same construction using the complement side. Two different stars have exactly one common partition iff their labels intersect in m−2 points (then the same side is their union). They have two if the labels are disjoint, by choosing which of the two remaining coordinates goes on either side, and otherwise zero. Hence one-point intersection among stars recovers the ordinary Johnson graph J(2m,m−1). Its automorphisms are the coordinate permutations (see [Ganesan's clique proof](https://epubs.siam.org/doi/10.1137/090765596)). They act faithfully on our register: each partition is the unique intersection of two of its stars with labels overlapping in m−2 points. Conversely every coordinate permutation preserves T.

So after opposition, for all m≥4 there is no extra reversal rung: S_(2m) is already complete (compare the [classical six-coordinate exception](https://math.stanford.edu/~vakil/files/sixjan2308.pdf)). Before opposition the affine group is S_(2m)×C2 by the same facet-pair argument as in the five-cube slab. Its tower repeats abstractly by the sign shear on the central C2 and is not complete. Thus the five-step completion in the archived six-coordinate case is genuinely exceptional in this family, not a pattern forced by adding reflected caps.
