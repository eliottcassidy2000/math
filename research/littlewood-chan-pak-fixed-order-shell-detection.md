# Fixed-order probes identify the whole Chan–Pak shell response

This extends [Abel's five-to-seven shell synchronization](https://github.com/eliottcassidy2000/abstract-structures/blob/8f48c2c30b6042628fa75244223461fd40488c12/abstract-concepts/chan-pak-five-seven-shell-exact-synchronization.md) and the [rooted shell observer](https://github.com/eliottcassidy2000/math/blob/a5d5298d5d4ccd07fc1e666fa8da272eb73ada9b/research/erdos-chan-pak-circulant-shell-prime-observers.md). It is an exact test for a fixed substitution scheme, not an existence theorem for arbitrary prescribed prime counts.

## The same-order test

Let a marked shell admit at most m occupied core visits. Its count, after replacing the mark by a nonempty tournament U, is a linear combination of P_U(1),...,P_U(m), where P_U(k) counts ordered k-path covers allowing empty paths. To verify that two such responses are scalar multiples over the integers, it suffices to test **m cores of one common order n**, for any n≥max(1,3(m−1)). In particular every test core can be odd without varying order or using general tournament enumeration.

Write C for a directed triangle. For j=0,...,m−1, use the ordered join U_j of j copies of C and n−3j singleton components. Ordered joins multiply P(k): each slot restricts to one path (possibly empty) in each component and these paths concatenate uniquely in component order. Direct counting gives P_C(k)=k³+2k (three Hamilton paths, six ordered covers into two nonempty paths, six into three). Thus
```
P_{U_j}(k) = k^n (1+2/k²)^j.
```
For the matrix with j down the rows and k=1,...,m across the columns, the determinant is
```
(-1)^binom(m,2) · 2^binom(m,2) · (m!)^(n-2m+2) · ∏_{1≤i<k≤m}(k²−i²).
```
This is a column-scaled Vandermonde in the distinct numbers 1+2/k². Consequently these tests identify the full response over Q, not just an evaluation on one symmetric core. They also identify the full coefficient vector modulo every odd prime power p^a with p>2m−1: every difference k²−i² factors as (k−i)(k+i), with both factors less than p. For smaller primes this determinant gives the exact obstruction to using the probe matrix as an invertible change of coordinates; a singular matrix does not establish a universal congruence on its own.

For Abel's m=2 pair the two three-vertex cores read (49,343) on the transitive triple and (75,525) on the directed triangle. The determinant is −12. These two checks already force exact sevenfold synchronization for every nonempty core; either check by itself cannot identify both coefficients.

## What cannot be synchronized with a bare core

No nontrivial strongly connected rooted shell gives H(S[U])=c H(U) for all U, for any fixed c. The failure persists if U is restricted to odd, strongly connected cores of growing order.

Let c_j count external layouts with exactly j occupied visits. Here c_1=H(S). Moreover c_2 is at least the number of directed Hamilton cycles in S: remove the marked vertex from each cyclic ordering, put the remaining vertices in the resulting linear order, and occupy both end gaps. These are distinct two-visit layouts. A strong tournament of order at least 3 has such a cycle by [Camion's theorem](https://doi.org/10.1016/0166-218X(92)90233Z).

If U has n vertices, cutting any of its Hamilton paths at each of the n−1 internal positions gives (n−1)H(U) distinct ordered covers by two nonempty paths (concatenation recovers the path). All other layouts contribute nonnegatively. Hence
```
H(S[U])/H(U) ≥ H(S) + (n−1)c_2.
```
This proves the no-go for a bare-core scalar multiplier, including 7. The elementary triangle shell attains the bound at U=C: its coefficients are c_1=3 and c_2=1, and the core has H=3 and exactly six two-path covers. On Abel's lower shell the same bound is 6n+7; equality again occurs for U=C, whose output is 75. The synchronized construction scales the **whole two-coordinate response**, not H(U) in isolation.

For a further distinction, the two-path bound misses a geometric statistic of the circular orders of U. For n≥2 let A_b count oriented cyclic orders with exactly b backward adjacencies, up to rotation (not reversal). Then H=nA_0+A_1 and Q_2=2[binom(n,2)A_0+(n−1)A_1+A_2]. Indeed a linear path cuts one seam, and a two-path cover cuts two seams and orders the two blocks. The exact excess over the cutting lower bound is therefore (n−1)A_1+2A_2. This explains why replacing an observer with a bare Hamilton count can lose information even when the Hamilton cycle count is tracked separately.
