# The double-inner edge spectrum has only logarithmic counting error

Start with the [double-inner exact reflection law](https://github.com/eliottcassidy2000/math/blob/d5f2a6c1f9cd05b895320c3d6ebf739bd03b6907/research/gilbreath_double_inner_color_edge_excess_reflection_20261215.md): S₂={0,1}, L_j=2^(j−1)−2j+4, and S_j=S_(j−1)∪(L_j−S_(j−1)). For j≥5 the two copies are disjoint, separated by a gap of length 2j−9, and S_j is symmetric about L_j/2. The resulting infinite set S has
```
|S ∩ [0,X]| = (5/8)(floor(X)+1) + O(log(2+X)).
```
This improves the earlier log-squared discrepancy. It still refers to integer excess parameters at sufficiently large widths, not actual consecutive-prime frequencies.

## Why the stage errors do not accumulate

Let h_j(z) count S_j in [0,z), with integral z∈[0,L_j+1]. Write its discrepancy as E_j(z)=h_j(z)−(5/8)z. Then E_j(L_j+1)=(5/8)(2j−5) because |S_j|=5·2^(j−4) for j≥4. On the old left block E_j(z)=E_(j−1)(z); across the gap it decreases linearly to the discrepancy at the start of the right block. That latter value is
```
E_(j−1)(L_(j−1)+1) − (5/8)(2j−9) = 5/4.
```
The right block is *the same ordered word* as the old left block, not a new reversal: S_(j−1) is symmetric about L_(j−1)/2. Its discrepancy is therefore the old prefix discrepancy plus just **5/4**. Thus a stage increases the largest discrepancy by at most 5/4 (indeed the right endpoint is maximal by induction), and never decreases the minimum after j=4, since the gap stays above zero. In particular for j≥4 the maximum is (5/8)(2j−5) and the minimum is 0, attained at z=0. For the infinite set, pick the first stage whose supported interval contains the prefix; future additions start beyond that stage's endpoint. The stage index is O(log(2+X)). At X=L_j the discrepancy is of order j, so the logarithmic uniform order cannot be improved.

Equivalently the binary membership word doubles by concatenating two identical old words with a growing central zero block. This is an exact directed-composition dictionary; the shared old orientation is what prevents a log-squared loss when aggregating counts. It is independent of the [weighted parity lower screen](https://github.com/eliottcassidy2000/math/blob/291446cece953f42497919851aef53f3794936ad/research/gilbreath-known-wall-parity-sharp-pascal-defect.md), which cannot decide the exact upper-sign excess by itself.
