# One interval per largest-prime residue: an exact Frobenius support decoder

The [largest-prime stock theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5b53a8902eba8f30857d122e63784d1202895d67/cards/marked-ray-escape/frobenius-largest-prime-stock-exact-all-degrees.md) replaces the coefficient support by a sum of bounded prime stocks. Here is a further exact compression: **every residue modulo the largest prime is empty or has a single interval of attained sizes in that residue**. Just one lower endpoint per residue is needed (reflection supplies the upper endpoint). All endpoints can be computed in \(O(rP)\) bounded min-plus operations, with \(r\) distinct prime factors and \(P\) the largest. The algorithm does not unfold the \(q^D\) sites or use the product of the primes as its modulus.

Write \(D_j=\prod_{i\le j}p_i^{a_i}\), \(D_0=1\), \(P=p_r\), and \(B_i=(q^{D_i}-q^{D_{i-1}})/p_i\). The exact support, with \(h\) free rational sites, is
\[
 S=[0,h]+\sum_{i=1}^{r}p_i[0,B_i],\quad M=\max S=q^D-q+h .
\]
Define \(L_b\), \(0\le b<P\), as the least number in residue \(b\) obtained from just the smaller stocks and the free units. When computing this minimum, truncate every coordinate cap to \(P-1\): subtracting \(P\) copies of a coin keeps its residue and lowers its nonnegative sum. Set \(L_b=\infty\) if the residue cannot be achieved. Then the exact test is
\[
 k\in S
 \quad\Longleftrightarrow\quad
 L_{k\bmod P}\ \le k\le\ M-L_{(M-k)\bmod P}.
\]
An infinite endpoint excludes the residue.

## Why every surviving residue has only two endpoint holes

Fix every smaller coordinate (including the unit coordinate) modulo \(P\), choosing a feasible least residue tuple. Its anchor sum is at most \((P-1)(1+\sum_{i<r}p_i)\). Increasing a smaller coordinate by \(P\) adds one step of size \(p_i\) in quotient units \(P\); the unit coordinate gives steps of size one. The largest-prime stock supplies the entire quotient interval \([0,B_r]\). An added step no larger than \(B_r+1\) preserves an interval, so each fixed residue tuple gives one quotient interval, starting at its anchor.

For \(r\ge2\), \(D\ge6,\ D_{r-1}\le D/2\) and \(q^D-q^{D_{r-1}}\ge2^D-2^{\lfloor D/2\rfloor}\ge D^2\). The product of the distinct primes is at least one plus their sum, so \(B_r\ge D^2/P\ge1+\sum_{i<r}p_i\). Hence the shifts within a tuple are absorbed and the *starts* of any two tuple intervals in the same residue differ by fewer than \(B_r+1\) quotient units. The intervals all join. For \(r=1\) there is just the unit coordinate before the largest stock, with unique anchor per residue, and its repeated steps are one, so the same conclusion holds. Reflection about \(M/2\) gives the claimed upper endpoint.

## Cyclic min-plus decoder

Track a length-\(P\) array \(A\), starting with \(A[0]=0\), other entries infinite. Adding a smaller denomination \(d\) with cap \(B\), let \(J=\min(B,P-1)\). Since \(d\) is a unit modulo \(P\), enumerate target residues as \(di\bmod P\) for \(0\le i<P\). The exact update is
\[
 A'[di\bmod P]=di+
 \min_{i-J\le j\le i}\bigl(A[dj\bmod P]-dj\bigr).
\]
Scan \(j=-J,\ldots,P-1\) with a monotone minimum deque, yielding \(O(P)\) operations per denomination. The unit stock is treated the same way. This computes exact holes and their counts: for each surviving residue the length is \(1+(M-L_{(M-b)\bmod P}-L_b)/P\); sum these lengths and subtract from \(M+1\) for the number of unsupported sizes. Endpoint arithmetic after the bounded scan is on the big integer \(M\); it is not an enumeration of subsets.

For \(q=2,D=22,h=0\), period 11 suffices. The only active residues are \(0,2\); each has one progression, with lower endpoints 0 and 2. This is stronger than the earlier [full gap and two-prime support formula](https://github.com/eliottcassidy2000/math/blob/3514328ebeaed162d71a8c88b084209bda096afd/research/projective_frobenius_exact_max_gap_and_two_prime_support_all_fields_20261214.md), whose smaller coordinate chart used the period \(2\cdot11\). The right comparison here is to store just enough of the bounded small-prime mass to name the residue, then let the last field layer provide the whole interval.

This remains a test for charts invariant under the specified Frobenius, not for projective classes that require a repair extension. The archive moves are those of the preceding gap proof: Ferrers–Vitali overlap for interval joining, Pollock's residue stock for the bounded cyclic update, and the marked square-packing comparison for keeping only the information the next layer actually reads.

### Compact construction: two stored anchors suffice for a witness at every size

While computing the lower endpoints, retain a minimizing residue tuple for each populated residue (store a backpointer per residue per cyclic-minimum pass). For target \(k\) in residue \(b\), try the lower-endpoint tuple of \(b\) and the complement of the lower-endpoint tuple of \((M-b)\bmod P\); reduce the smaller coordinates of the latter tuple modulo \(P\). These are the actual low-start and high-end residue tuples, not anonymous inequalities. Their intervals overlap, by the same anchor-width bound, and their endpoints span the full target interval. **Therefore one of just these two tuples contains \(k\)**; no search over other residue tuples is needed.

To obtain the prime-stock coefficients inside the selected tuple, subtract its anchor and divide by \(P\), obtaining the quotient \(z\). The largest stock uses any coefficient in \([0,B_r]\). Process the other quotient denominations \(d\in\{1,p_1,\ldots,p_{r-1}\}\) in any order. If \(z>B_r\), take
\[
 \min\!\left(\text{remaining cap of this denomination},
             \left\lceil\frac{z-B_r}{d}\right\rceil\right)
\]
extra groups of \(P\) copies and subtract their quotient contribution from \(z\). If this step crosses into \([0,B_r]\) it cannot overshoot zero because \(d\le B_r+1\). Otherwise it used the entire cap. The known interval upper endpoint guarantees the process ends in \([0,B_r]\). The remaining quotient is the coefficient of the largest prime.

To expand a prime-stock coefficient into actual cycle lengths, reverse its interval-building proof: when a batch of \(J\) equal scaled lengths \(w\) was attached to an earlier full interval \([0,M_0]\), choose \(\min(J,\lfloor z/w\rfloor)\) copies, then continue with the remainder. If the batch is exhausted the remainder is at most \(M_0\) by total stock; otherwise the remainder is below \(w\le M_0+1\). Thus witness expansion costs one backward pass over the aggregated lengths, not one step per field site. The [normal-basis necklace address construction](https://github.com/eliottcassidy2000/math/blob/9a45eb6faf36a865b7e9443c70ec04706c58dbaa/research/projective_frobenius_compact_actual_bank_via_normal_basis_necklace_rank_20261214.md) then converts these cycle counts to a compact actual bank in a specified field basis. This separates the two anchors needed for size routing from the distinct problem of naming actual field elements.
