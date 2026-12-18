# Even dyadic collars attain the first-zero bound on exactly a square-root subfiber

In the [balanced Gray collar](https://github.com/eliottcassidy2000/math/blob/3b1f1fbaf789f2912d6ae606606dfdeefb1bcf6e/research/gilbreath-balanced-collar-maximal-gray-fibers.md), put N=2^r and use the word
```
(2,4,…,N, x, 2N−x, N,…,4,2),   x odd, 0<x<2N.
```
The [Lucas lock](https://github.com/eliottcassidy2000/abstract-structures/blob/d78706798f643220deaf8b48069f4ceafb9c053c/abstract-concepts/gilbreath-dyadic-collar-first-zero-lucas-lock.md) gives no leading zero before depth r+1 for even r. **For r=2m, exactly 2^m of the 2^r addresses have their first leading zero at depth r+1.** In the lower half x<N, the index (x−1)/2 written as an (r−1)-bit word is accepted precisely if it begins with 1 and its remaining bits are successive pairs 01 or 10. Reflection gives the upper half. This identifies the full earliest-hit fiber, not just an example at each width.

## Two-step recursion in the unfolded state

Reflection x↔2N−x preserves the whole unsigned first row, so take x<N and d=N−x odd. Track the right boundary of the left collar after appending x: X_0=x, X_1=d, X_(j+1)=|X_j−N/2^j| for 1≤j≤r−1. Its terminal height X_r is 1, since the successive folds halve the odd interval until only 1 remains.

Now append y=2N−x to that prefix and track the new right boundary Y. Then Y_0=y, Y_(j+1)=|Y_j−X_j|, with Y_1=2d and Y_2=d. The leading depth-r+1 read of the full word is the apex of exactly this prefix, namely Y_(r+1)=|Y_r−1|. We ask when Y_r=1.

For r≥4 set T=N/4. If d<2T then with e=|d−T| one has X_2=2T−d, X_3=e, Y_3=2e, Y_4=e. Thus the pair (X_3,Y_4) equals the original initial pair (X_1,Y_2), but for size T and hidden distance e. The remaining pivots start at T/2. This reduces the question exactly from r to r−2, with d replaced by |d−T|.

If d>2T then X_3=|d−3T|≤T and Y_4=2T−X_3≥T. For j=4,…,r−1 the entries X_j are at most T/2,T/4,…,4, totaling at most T−4 when nonempty. No subsequent subtraction can bring Y_r to 1. Hence the accepted lower-half distances obey the recursion
```
A_2={1};
A_r={ N/4−e, N/4+e : e in A_(r−2) },  r even, r≥4.
```
For r=2 the condition is Y_2=d=1. These preimages are distinct and all are strictly between 0 and N/2, giving 2^(m−1) in the lower half. The promised index language follows by induction: if the smaller accepted distance has index (e−1)/2 with leading zero followed by 01/10 pairs, the index (d−1)/2 prefixes 01 or 10 after that leading zero, possibly complementing the remaining pairs. Equivalently write it as 0 followed by m−1 pairs 01 or 10: in the plus branch the first pair is 10 followed by the smaller suffix; in the minus branch it is 01 followed by the complement of the smaller suffix. Since x=N−d, its index is the complement of the distance index. At depths below r, the leading unsigned value is 2, and at depth r its parity is odd, so every zero counted above is indeed first.

This statement concerns the [Gray wheel model](https://github.com/eliottcassidy2000/math/blob/3b1f1fbaf789f2912d6ae606606dfdeefb1bcf6e/research/gilbreath-balanced-collar-maximal-gray-fibers.md), and scaling preserves it by homogeneity. No actual-prime realizability is assumed. The [sequential cap decoder](https://github.com/eliottcassidy2000/math/blob/51a406f122c17841a0051f2b9bceb328d9c1a269/research/gilbreath-sequential-two-cap-mirror-decoder.md) motivates keeping the paired carries after a real sequential fold rather than resetting. The [fixed-gap first-hit collision](https://github.com/eliottcassidy2000/math/blob/d254b59ddd0a9da17a55f37948766d9ee8ed5b49/research/gilbreath-exact-two-collars-and-equal-first-drop-height.md) shows why one signed or unsigned boundary height does not describe later times. The [tetrahedral Rule 90 overlap](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/rule90-tetrahedral-xor-and-fourfold-overlap-carry.md) distinguishes equal XOR from integer carry; Lucas only gates eligibility here, while the two-step integer recursion decides the actual zero.
