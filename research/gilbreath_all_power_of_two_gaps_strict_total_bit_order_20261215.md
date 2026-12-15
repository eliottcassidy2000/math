# All power-of-two gaps are strictly ordered by the Gilbreath correction-bit cost

**Proved for the named two-output correction bank.** At depth N=2^k, and modulo 2^s for every s>=2, the total bit costs of gaps
```
1, 2, 4, ..., 2^k
```
strictly increase in that order. Larger gaps are already disjoint and have the same cost as gap N. No statement here compares arbitrary non-dyadic gaps or predicts the actual prime signs.

[Hadamard](https://github.com/eliottcassidy2000/math/blob/da2d6009ac7d89f9f1a7db0aee15b5f29ef4beaa/research/gilbreath-adjacent-beats-gap-two-all-dyadic-bit-precisions.md) proves the first pair, and the [penultimate runner-up calculation](https://github.com/eliottcassidy2000/math/blob/25ff7a238a528c2722d6bd3fb7c110e02fbd16b0/research/gilbreath_penultimate_carry_layer_all_two_output_extremizers_20261215.md) shows why it would be wrong to prove this layer by layer: at depth 1,024 both gaps 2 and 4 beat adjacency on one layer alone. The exact weighted-row operation comes from the [single-stride carry transfer](https://github.com/eliottcassidy2000/math/blob/ee836894b0782891987757c657e82000b0842e16/research/weil_gilbreath_dyadic_stride_all_precision_borrow_transfer_20261215.md).

## Carrying the same pair through one stride doubling

For row u, put b_u(v)=v_2 binomial(u,v) and H_u(d)=Σ_(0<=v<=u−d) z^max(b_u(v),b_u(v+d)). Define
```
H_k[d]=Σ_(u<2^k) H_u(d),
V_k[d]=Σ_(u<2^k−1) z^v₂(u+1) H_u(d).
```
The bit saving from overlap is [z^(s−2)] H_k[d]/(1−z)^2. This holds because an overlapping site saves the smaller of the two separate bit prices, hence the price corresponding to the larger borrow count.

The even-offset positions of row 2U have the valuations of row U. Its odd offsets have those of row U−1 plus 1+v₂(U). Both offset parities of row 2U+1 give row U. Consequently for d>=1,
```
(H_k[2d],V_k[2d])^t = M (H_(k−1)[d],V_(k−1)[d])^t,
M=[[3,z],[1,3z]].
```
For the weighted row, the even original rows have weight 1 and the odd rows have weight z^(1+v₂(U+1)); the missing final row is carried along in V. Both valuations are therefore still on the same named pair.

Let D(x), F(x) be the generating functions in k for H_k[1]−H_k[2] and V_k[1]−V_k[2]. Write Z_j=(1,0) M^j (D,F)^t. The numerator for comparing gaps 2^j and 2^(j+1) is x^j Z_j. Thus it suffices to prove positivity of Z_j/(1−z)^2.

## Separate a positive finite part from the signed borrow tail

Set E(x)=1−3(1+z)x+8zx², A(x)=1−2(1+z)x, C(x)=(1−x)(1−zx). Hadamard's generating-function calculation gives
```
C Z_0 = x + z x² A/E.
```
The weighted row recurrence gives
```
C Z_1 = 3x + z(2+3z)x² + 8z² x³ A/E.
```
For a check of the second equality, in the notation of the gap-two proof the generating functions for H_k[1], V_k[1], and the weighted single-row sum W are x(1−zx)/((1−x)E), 3z x²/((1−zx)E), and x/E. At the next depth V[1] advances by 3zW+zV and V[2] by H+3zV, so F=x(3zW−H−2zV). Substitute in Z_1=3D+zF.

Write
```
C Z_j = P_j + z(8z)^j x^(j+2) A/E.
```
Cayley–Hamilton for M gives Z_j=3(1+z)Z_(j−1)−8z Z_(j−2), so the finite part obeys
```
P_0=x,    P_1=3x+z(2+3z)x²,
P_j=3(1+z)P_(j−1)−8zP_(j−2)−z(8z)^(j−1) x^j A,   j>=2.
```
The negative terms here do not make the finite part negative. To see this, put f_n=[y^n](1−3(1+z)y+8zy²)^(-1), f_n=0 for n<0. Both f_n−3 f_(n−1) and f_n−3z f_(n−1) are coefficientwise nonnegative: factor the denominator as (1−3y)(1−3zy)−zy² and expand geometrically, canceling the appropriate linear factor. It follows from the recurrence for P that
```
[x] P_j   = f_j−3z f_(j−1),
[x²] P_j  = z[(2+3z)f_(j−1)−8z f_(j−2)],
[x^r] P_j = z(8z)^(r−2)[2(1+z)f_(j−r+1)−8z f_(j−r)],  r>=3.
```
The first line is nonnegative by the cancellation above. In the second, (2+3z)f_n>=15z f_(n−1) by the two inequalities. In the third, 2(1+z)f_n>=12z f_(n−1). These prove positivity coefficient by coefficient without requiring the original overlap difference to be positive.

Finally Hadamard's identity
```
A/((1−z)^2 E)
= 1/((1−z)^2[1−(1+z)x]) + 2x²/([1−(1+z)x] E)
```
has all nonnegative coefficients. Divide the finite-part identity by C(1−z)^2. Both parts now have nonnegative coefficients. Since [x z^0] P_j=3^j, the factor x^j/((1−x)(1−z)^2) supplies strict positivity for every k>=j+1 and s>=2. This proves the stated ordering (if k<=j both gaps are disjoint).

## Independent finite replay and boundary

For k=1..25 and j=0..k−1, a digit DP for each of the two separations counts overlap by the maximum of the two borrow counts. At each bit choose the row bit and the first offset bit, compute the second offset bit by adding the marked separation with its own carry, and update the two subtraction borrows and their counts. Accept only paths with all three final carries zero. A gap equal to 2^k has zero overlap. Sum the resulting overlap counts first by threshold and then by bit precision. All **6,175** comparisons (thresholds 0..k+1, extending the saturated counts past k−1) are strict in the proved direction.

The next optimization question is not settled by this ladder: odd or general mixed-bit gaps do not obey the same two-state stride iteration. The [all-address saturation result](https://github.com/eliottcassidy2000/math/blob/25171a784b8a339aef5936d131aee4ced4c23a36/research/gilbreath_arbitrary_starts_saturation_power_rows_20261215.md) tells when the address bank stops growing, not the weight of the intermediate layers. None of these bank bounds supplies the correction signs at the prime-2 wall.
