# 26 physical reads suffice over the integers; only one ternary erasure fails

In the [two-error phase-read problem](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md) use the same 16-row unimodular basis B and the following ten extra physical rows, in order:

    [17,21,23], [17,21,31], [7,13,15], [3,17,21], [15,23,27],
    [7,9], [7,13,23], [21,27,31], [17,25,31], [5,21,25].

All 26 raw Boolean rows are distinct. Of the 14,950 four-row deletions, 14,949 have an integer left inverse. The unique exception deletes **zero-based full-bank rows 6,7,17,23**, where the two nonunit-pivot columns left after eliminating surviving identity coordinates are 6 and 7. This block has maximal-minor gcd 3 and rational rank two (its entry gcd is 1). Every deletion therefore permits unique recovery over Z by exact rational elimination, and over any Z/MZ with gcd(M,3)=1 by modular left inverses. The two-error decoder follows by checking candidates on surviving rows: two distinct states would have to disagree in at most four coordinates, which is impossible over those domains.

The **26 bound is optimal** for each modulus with 2 dividing M and 3 not dividing M, and for exact integer recovery by binary-linear physical rows *if* binary recovery is also required. Bare integer recovery alone does not inherit the binary lower bound: full rational rank does not imply full rank mod 2. Thus 26 is an upper bound for integer-only recovery; the [length-25 binary exclusion](https://doi.org/10.1109/TIT.1987.1057263) proves the optimum for the bank design that includes the binary field. There is still no universal 26-bank for every modulus in this calculation.

For the unique exception the surviving projected rows are all multiples of (1,1) mod 3. The state difference e_6−e_7 in the systematic coordinates has codeword support exactly the four erased positions mod 3. Over any modulus M divisible by 3, multiply this difference by M/3 to obtain the same obstruction. Thus the single failure is genuine. It separates unique integer recovery, modular recovery, and recovery with an integral left inverse.

## Replay

In the [earlier 27-read replay](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md#exact-replay), substitute the ten rows above as L and keep B and all row transforms unchanged. The routine returns exactly

    tests = 14740
    fails = [{I:[6,7], drop:[1,7], g:3}]

Add the 210 vacuous cases where all 16 identity rows survive. The tested transforms have maximum absolute coefficient 41, so all determinant and gcd checks of order at most four are exact in ordinary integer precision. A search starting from two-error binary distance produced the list; the minor tests, not the heuristic, certify the result.
