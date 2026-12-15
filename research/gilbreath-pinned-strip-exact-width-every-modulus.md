# Exact pinned Gilbreath strip width for every modulus

This sharpens the [dyadic first-overflow theorem](https://github.com/eliottcassidy2000/math/blob/3c3eb8e234a99e333c287c909e6d9cd8646590f2/research/gilbreath-dyadic-strip-sharp-width-and-first-overflow-bit.md), which gave the arbitrary-modulus lower bound. The bound is attained for **every** modulus on nonnegative integer tapes, even when the entire triangular residue chart is supplied. The construction also isolates a single address, as in the variable-modulus marked-read issue, rather than presenting two indistinguishable bulk models.

For row r and column j≥0 write x_(r,j) for the absolute difference cell with x_(r+1,j)=|x_(r,j+1)−x_(r,j)|. Assume x_(r,0)=1 on the whole finite wall. When M≥3, set
```
b = lcm(2, M/gcd(M,2)),
J = 1 + ceil(log_2 b).
```
The complete residue chart recovers columns 0 through J−1, and not always column J. At that first failing column, the **only** ambiguous parent size is B=b. For M≤2 the first failing column is 1, with the two choices 0 and 2.

Indeed x_(r,j)≤2^j and all off-wall cells are even. Given the previous column, a legal inverse has candidates A+B and A−B, the latter only when A≥B. They alias precisely when B>0 and M divides 2B. At j=1 the parent is a wall 1; at later j the first positive even multiple allowed for B is b. At j=J the cap 2^(J−1) is strictly less than 2b, so no second value of B can alias. If b is a power of two the first alias forces A=B=b, recovering the all-plus rigidity. If b is not a power of two, a saturated left parent is still enough even though the right is not saturated.

**Sharpness for all M.** Begin with the top prefix (1,2,4,…,2^(J−1)). Its entire smaller triangle has x_(r,j)=2^j independent of r. The right edge just outside this triangle has recurrence
```
b_0=1,
b_c=2^(c−1) ± b_(c−1)  (1 ≤ c ≤ J−1).
```
Every even integer in [0,2^c] occurs as b_c: the two signs take the known interval of even values into its lower and upper halves, with c=1 giving {0,2}. Equivalently, given b_(J−1)=b, set b_(c−1)=|2^(c−1)−b_c| downwards; the last value is 1. Append either 2^(J−1)−b or 2^(J−1)+b to the prefix. Both triangles share the constructed right edge from the **first difference** onward, since the appended values are exactly b away from the last prefix value. They are identical at every cell except the appended top cell itself, which differs by 2b. All wall values are 1 and the full modulo M arrays are equal. For M≤2 apply the same argument directly to (1,0) and (1,2).

Examples:
* M=3: J=4 and b=6. The two top tapes are (1,2,4,8,2) and (1,2,4,8,14).
* M=12: J=4 and b=6 **again**. The same example has complete mod-12 equality. In general, M odd and 4M give the same b and width when M≥3: parity has already been supplied by the wall. Counting raw modulus size overestimates information.
* M=8: J=3, b=4 and the pair is the known (1,2,4,0),(1,2,4,8).
* M=16: J=4, b=8, so it has the same recovered width as M=3 but different first potentially ambiguous parent. The marks to retain are not interchangeable merely because the widths match.

**Local mixed-modulus version.** With any marks on preceding columns, the forward answer at a cell with already known parents is exactly ambiguous iff both candidates are legal and 2B is divisible by the least common multiple of the moduli read *at that cell*. Additional precision at every other cell of the minimal example cannot resolve it: all those cells are already equal as integers. This is an exact sharp bound for finite pinned-wall charts, not a claim about future marks in a larger triangle, prime-labelled tapes, or the unknown next wall cell of actual consecutive primes. In particular the [sharp-cap full-sign prime-prefix obstruction](https://github.com/eliottcassidy2000/math/blob/28430963a3ecd2bf81e369d5f00fa64ff5982d59/research/gilbreath_sharp_cap_binary_alias_classification_prime_prefix_20261215.md) answers a different question and is not bypassed by this synthetic construction.

Finite replay tested the first-failure formula, the whole-chart congruence, and both exact walls for all 2000 moduli 1 through 2000.
