# Sharp two-ended decoding of a Collatz halving word

Use the [affine diamond constant](https://github.com/eliottcassidy2000/math/blob/9a3c3f0b4785ad8627c305ba6dce8a405ce411fd/research/collatz-affine-diamond-exact-marked-modulus.md) for words of k odd steps and H total halvings:
```
S_i=a_1+...+a_i, S_0=0;
C(a)=sum_(i=0..k−1) 3^(k−1−i) 2^S_i,
D(a,b)=(C(a)−C(b))/2.
```
For words on {1,2}, let j be the length of their common prefix and t the length of their common suffix. For distinct words with the same k,H, the exact result is
```
v_2(D)=S_j,      v_3(D)=t.
```
Thus in the low bits of the same affine carry the binary end reads from the start, the ternary end from the finish. This is an exact readout for the one-band alphabet, not a claim that both words are realizable in an actual cycle or from the same integer.

## Two valuation laws

For arbitrary positive halving words of fixed k,H, the first unequal partial sum gives v_2(D)=S_j+min(a_(j+1),b_(j+1))−1: on the smaller partial sum’s side its term is the only one at that valuation. There must be an unequal partial sum before the terminal position because H is fixed. On {1,2} the minimum step at the first disagreement is one. For the ternary order, every common terminal exponent deletes the same term 2^(H−a_k) from C, leaving three times the earlier word’s constant. Once the terminal exponents differ, they differ in parity on {1,2}, and the remaining terminal powers of 2 differ modulo 3. Division by 2 is a unit at 3. Keeping the total H fixed at every deletion is essential.

In particular a residue modulo 2^r identifies exactly the prefix through its first running sum at least r (or the entire word if the threshold exceeds H). A residue modulo 3^μ identifies exactly the last μ symbols, up to exhausting the word. Here the residues are of the integer (C−3^(k−1))/2; the subtraction just chooses the common origin. The equivalence classes of a combined read are intersections of these two word restrictions. Once the revealed prefix and suffix are disjoint, the number of completions is the binomial coefficient for distributing the remaining twos among all remaining slots. Overlapping consistent restrictions leave only one word.

## Sharp budget for identifying every word

Write m=H−k for the number of twos. The cases m=0 or m=k are singleton families. Otherwise, if 0≤μ≤k−2, put J=k−μ−2. The read modulo 2^r 3^μ is injective on the whole family **iff**
```
r > J + min(J,m−1).
```
If μ≥k−1 it is injective without a binary read. To see this, a collision must have common suffix length at least μ, and there must be at least two differing positions between common prefix and suffix (fixed H). Hence j≤J. At least one two is needed beyond the common prefix in each word to balance the disagreement, so the prefix sum is at most j+min(j,m−1). Conversely choose a prefix of J symbols with min(J,m−1) twos, then swap 12 and 21, then fill a common suffix of μ symbols with the remaining twos. This saturates both valuation bounds. The smallest numerical signalling modulus in this two-prime family is therefore
```
min(2^(H−2), 2·3^(k−2)).
```
Indeed, moving μ up in the piece J≥m−1 multiplies the least sufficient modulus by 3/2; in the piece J≤m−1 it multiplies it by 3/4. The minimum occurs at an endpoint, and μ=k−1 without binary costs more than μ=k−2 with one bit. For example k=8,H=12,μ=3 requires r=7 exactly; the pair 22212111 and 22221111 saturates the failure at r=6.

Exact replay tested both valuations and the sharp frontier over all 8,533 unordered equal-total, equal-length distinct pairs on {1,2} of lengths 2–8. A direct replay builds C by c←3c+2^S at each successive prefix, increments S by its step, and strips factors of 2 and 3 from the difference divided by 2. In each group keep the maximum first valuation over pairs with second valuation at least μ.

## Archive bridges

- [March depth/width/carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a) suggests locating the first unequal binary place before declaring a scalar mark recovered. Here it is an exact running-halvings position.
- [September signed affine returns](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2) retain an affine carry that cancels out in the gap chart. This result prices the lost carry, not the homogeneous comparison.
- [December two-ended mod-three seam](https://github.com/eliottcassidy2000/math/commit/e1ac9b9deb5d58dcad535e407f37e932e5d7ab50) supplied the idea to keep both addresses. Here each is an exact valuation of the same obstruction, rather than an auxiliary filter.

For a larger alphabet the last disagreement can have equal parity, so the ternary rule can fail. This is why the result fits the one-dyadic-band verifier, not an arbitrary multiband itinerary or a Collatz termination proof.
