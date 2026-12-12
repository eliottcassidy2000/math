# Two different 19-color views and the exact ternary gluing loss

The [repair orbit census](https://github.com/eliottcassidy2000/math/commit/da0de03380f67a41bf6148be535bc121064a0be5) gives 33 inner colors acted on by chart S₃. Their outer orbits consist of two singletons, five of size two, three of size three, and two of size six. The [physical 19-color census](https://github.com/eliottcassidy2000/math/commit/f51349b4d745cdec3b1b63f4ecbe8e43cbb64ec0) is the quotient by one chart reflection. There is a different 19-color view: quotient by the three-cycle of charts.

## Same count, different information

On a transitive orbit of size 1,2,3,6 a reflection has respectively 1,1,2,3 orbits; a three-cycle has 1,2,1,2. Both totals are 19. Fixing both would give the same 12 full colors, but their separate partitions are not the same. Over the rationals, the permutation module on the 33 labels has 12 trivial copies, seven sign copies and seven standard two-dimensional copies. This also follows by decomposing, for each outer orbit, its constants, the parity contrast when present, and the remaining dimensions. A reflection view retains one line from each standard copy and loses all seven sign contrasts. The three-cycle view retains the signs and loses the entire standard sector. Their linear readings together have rank 26. Two distinct reflections also give rank 26, but recover the standard sectors rather than the signs.

## Integral gluing: two reflections and a three-cycle

Give each inner color an independent integer weight. A read for a subgroup gives the sum of the weights on each of its orbits, once (a fixed-point orbit gives its weight, not a multiplied weight). Use the 19 orbit sums of each of two distinct reflections and the 19 of the three-cycle. The combined 57×33 integer reader has full rational rank and nonzero Smith diagonal
  
  1 repeated 31 times, then 3,3.

The proof is blockwise on the twelve outer orbits.

- Size one is read directly. At size two the three-cycle fixes both labels, so it gives both weights. At size three the two distinct reflections fix distinct labels, and one pair sum recovers the remaining weight. These ten blocks give 21 unit invariants.
- On a size-six regular orbit the two reflections give the six edge sums of one alternating six-cycle. The row lattice is the kernel of the primitive functional which takes +1 on even labels and −1 on odd labels: change signs on one bipartition and use the signed incidence lattice of a spanning tree. It has five unit invariants. The three-cycle reads the two parity-side totals; on the primitive invisible alternating vector these take values 3 and −3. Thus the new invariant is exactly 3, not 1. There are two such blocks.

The two size-six blocks add ten more unit invariants. The reader is therefore injective over the rationals and over every finite field of characteristic other than three. Modulo three precisely two directions are lost, one in each regular orbit, and one extra ternary digit suffices. Adding other whole subgroup-orbit sums from S₃ cannot fix this: they either cancel the alternating vector or meet its parity side in three labels. An individually named inner color outside the averaged views repairs each missing direction with a unit read.

In this sense the two superficially identical 19-color quotients really carry different data. Their gluing needs both a third perspective and, if all reads stay averaged, the correct ternary precision.
