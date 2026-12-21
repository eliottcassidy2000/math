# Degree parity closes two fixed signed slab budgets

In [Littlewood's model](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md), the six hidden names are the vertices of a multigraph, and every physical read queries the two names on one edge. There are three copies per edge. The six words have entries indicating incidence. Unknown global sign adds their six bitwise complements. Let m be the number of reads, d_i the degree of name i, and δ_ij the distance of the two incidence words. Then δ_ij=d_i+d_j−2m_ij, so its parity is the degree parities' XOR, and
```
sum_{j != i} δ_ij = 2m + 2d_i.
```
Indeed each read counts four distances when it touches i, and two otherwise. To correct one wrong bit, every δ_ij must be in [3,m−3]. To recover under one declared erasure the range is [2,m−2].

## One wrong bit: nine fixed reads, no enumeration

If m=8, distances within each degree parity class are 4 and distances across classes are 3 or 5. The odd-degree class has even size, so either all degrees have the same parity or the sizes are 2 and 4. In the same-parity case the row sum is 20, making every degree 2, contrary to degree sum 16. In the split case each vertex in the four-name class has three distances 4 and two cross distances in {3,5}, whence 1≤d_i≤3. Each vertex of the two-name class has one distance 4 and four cross distances in {3,5}, whence 0≤d_i≤4. If the four-name class is even, it contributes degree sum 8, while the other two odd degrees contribute at most 6. If it is odd, refine the row condition: the two cross distances are either both 3 (d=1) or both 5 (d=3). For an even vertex in the two-name class the number of cross distances equal to 5 is its degree (sum the row as 4+12+2d). Hence both even vertices have identical degrees k, where k is the number of odd vertices of degree 3. The total degree is then 2k + (4+2k) = 4+4k, forcing k=3. An even degree cannot be 3. Thus eight is impossible. A smaller bank extends to eight by adding unread edges. The known nine-read construction is a six-name star plus a 4-cycle on four leaves.

## One declared erasure: six fixed reads

For m=5, same-parity distances must be 2 and cross-parity distances must be 3. The row identity becomes 2d_i = number of opposite-parity names. One parity class gives all degrees zero; split sizes 2 and 4 give degree sum 8, not 10. Neither can occur. Six reads on a simple 6-cycle give distances 2 or 4, both legal, so six suffice. These are physical-edge budgets, not relative gauge-bit or triangle-register budgets.
