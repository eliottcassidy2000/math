# Arbitrary-depth no-carry banks and unit-wall cooling share an exact bit count

At cut d, use the no-carry parity bank with cells (a,b) satisfying a&b=0 and a+b<d. This is the parity matroid from the [dyadic tensor construction](https://github.com/eliottcassidy2000/math/commit/27b88d4fbb8f0252148e7b24b88b9c9e104d872c), not a bank of independently adjustable comparison signs. Let C_d be its binary evaluation code, including only these cells. Its exact minimum nonzero response size at **every** d≥1 is
```
δ(d)=2^(v₂(d)+popcount(d)−1).
```
This is also the reciprocal of the least binary-driver density for column d in [Littlewood's unit-wall cooling theorem](https://github.com/eliottcassidy2000/math/commit/18d874e00b108060427c7f2963ebd0f912a3b2c3). One formula prices parity erasure at that depth, the other prices actual cooling time per height for a certified unit wall. It does not make the original prime wall binary.

**Recursive carrier.** Write d=B+r, B=2^n, 0≤r<B. Embed the parity polynomials into a full ternary tensor by multiplying by the common factor (1+X)^(2B−1−d). This retains all linear dependencies and exposes one ternary digit per binary bit: at each position its factors are 1+X^(2^k), X^(2^k), and 1 according as neither endpoint, left, or right is active. For the highest bit, an inactive choice allows the whole lower B bank, whereas either active choice allows precisely the same lower r bank. The latter is a coordinate restriction of the former. Thus, writing F|_r for restriction to those lower slots, the exact read code is
```
C_(B+r) = { (F,L,F|_r+L) : F∈C_B, L∈C_r }.
```
To see surjectivity, before puncturing take two independent lower codewords U,V. The branches are U+V, U, V. Once their sum F is prescribed, any allowed L lifts to some U by the definition of restriction; put V=F+U. For r=0 only the full branch remains. In particular rank(C_(B+r))=B+r.

**Minimum distance.** A word with F≠0 has weight at least B by the full dyadic tensor's minimum distance. When r<B, that bound is attained by a product minimum word supported only where all n lower coordinates are active. Its least admissible activity mask is B−1, so F|_r=0 and L may be zero. A word with F=0 has weight 2 wt(L). Therefore δ(B+r)=min(B,2δ(r)) if r>0, with δ(B)=B. Iterating gives the formula: each removed high set bit doubles the smaller-depth distance, and the resulting exponent never exceeds log₂ B.

**All minimum masks, by recursion.** Let A(d) count them. If δ(d)=2δ(r), the zero-full-branch minima contribute A(r). If δ(d)=B, the nonzero-full-branch minima require wt(F)=B and L=F|_r+L=0. A dyadic minimum is a product of two allowed sites per ternary factor. Let m be the activity mask of coordinates where both allowed sites are active. The smallest activity mask on that product support is m, so exactly the products with m≥r vanish on the restriction. There are 2^(n−popcount(m)) products for each m. Hence add Σ_(m=r..B−1)2^(n−popcount(m)) in this case; on equality of the two branches, add both contributions. In particular A(B)=3^n. This shows exactly which erasures first prevent identification of the original source parities, also between dyadic cuts.
