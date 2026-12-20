# Thirteen lanes are necessary and sufficient for the nine-CM wheel with one erasure

[Gauss's minimum-bank count](https://github.com/eliottcassidy2000/math/blob/8e7fb546b7724f3e37f6356ed3fc8fd3c0ed61a3/research/gauss-elliptic-optimal-multiquadratic-trace-banks.md) gives nine lanes before faults. [Shannon's Sperner construction](https://github.com/eliottcassidy2000/math/blob/e4d636f169a7a5fe4aaff835e5c15c129b19931a/research/shannon-elliptic-sparse-multiquadratic-lanes-and-sperner-erasure.md) preserves those nine and repairs one erasure with five extras. If all lanes may move, the sharp answer is **13**, of relative density **13/512**. This is cofinite trace identification over Q up to Q-isogeny under deletion of an entire named lane, not a finite rank algorithm.

## Dual criterion: a circuit must be a flat

Apply [Riemann's criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md) after each possible lane deletion. In the common field of the nine independent CM characters write the lane vectors as the columns of a 9-by-n binary matrix G; the rows are indexed by the CM characters. For a sufficient bank G has full row rank. Take any (n−9)-by-n parity-check matrix H for row(G), so ker H = row(G).

- The whole bank is still spanning after any single deletion iff ker H has no weight-one word, i.e. iff H has no zero column.
- Let T be the support of one CM row. Its visible lanes are exactly the complement. Without erasure their span has codimension one iff the only words of ker H supported on T are zero and 1_T. Equivalently T is a circuit of H: the H-columns of T have a unique relation, involving them all.
- Erasing a visible lane e adds e to the set permitted for a word supported in the invisible positions. The dimension stays one iff H_e is outside the span of H_T. Erasing an invisible lane does nothing. Thus the CM test survives every erasure iff T is a circuit and no column outside T lies in its span. This is the circuit-flat test.

## Lower bound

Suppose n≤12. Put s=n−9≤3. A private circuit-flat must have size at most s: it has rank |T|−1 and this span cannot be the full check space because there are columns outside T. It cannot be a singleton (no zero columns). A size-two circuit uses the only two copies of some nonzero column type. A size-three circuit uses three distinct types, each occurring once. The union of all possible supports thus consists of the pairs from exact doubletons and the positions from singleton types. If there are b doubleton types and a singleton types, the span of their support words has dimension at most b+a: each doubleton contributes only its pair word, and each singleton at most one coordinate. There are at most 2^s−1≤7 nonzero types. Hence the nine independent CM rows cannot all satisfy the circuit-flat test.

## Thirteen-lane certificate

Take the H-columns to be the four-bit vectors 1,2,…,13. Give G these nine row supports:

    {1,2,3}   {1,4,5}    {1,6,7}
    {1,8,9}   {1,10,11}  {1,12,13}
    {2,4,6}   {2,8,10}   {4,8,12}.

Each row is a line of three different nonzero vectors whose XOR is zero. Its span has exactly those three nonzero vectors, hence the circuit-flat test holds. In the first six rows the odd coordinates 3,5,7,9,11,13 certify their independence from the last three. The last three are independent by coordinates 6,10,12. Thus these rows span ker H. The 13 columns of G are distinct and nonzero; treating the first row as the low bit, their integer labels in order are

    63,193,1,322,2,68,4,392,8,144,16,288,32.

Assign the rows to the nine CM characters in any fixed order. Since the −4 row has weight three, three lanes are on the ordinary Paley tournament side (p≡3 mod 4); the other ten use the marked two-shore read. Chebotarev supplies the density of each lane. This construction moves away from the minimum pre-erasure basis; it does not contradict the five-extra lower bound when that basis is held fixed.

The structural transfer is from [named no-reread Sudoku](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) to exact deletion of one register, from [Schläfli reference matching](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) to retaining flats rather than row weights, and from the [projective K4 cut](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md) to a marked line in a projective check space. Only the last algebraic identification and the circuit-flat test do work in this proof.
