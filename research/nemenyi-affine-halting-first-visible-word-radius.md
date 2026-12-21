# First visible word in the two-generator delayed quotient

This sharpens the query cost in [Littlewood's two-generator affine compiler](https://github.com/eliottcassidy2000/math/blob/788795daef555132a75aa0919f2dac74c80c2773/research/littlewood-halting-two-supplied-generators-infinite-centerless.md), not its tower calculation. In the marked groups the translation generator is a=(1,1) and t acts by (2,3). The quotient reduces only the second rail modulo a prime p>7. Let R(p) be the length of the shortest word in a,t and inverses that is nontrivial on the original rails but trivial in the quotient.

**Exact budget.** Over integer polynomials P with nonzero constant and leading coefficient,
```
R(p) = min { 2 deg P + ||P||_1 :
             P(2)=0,  P(3) is a nonzero integer multiple of p }.
```
Thus R(p) is logarithmic in p, with explicit bounds
```
2 log_3 p + 2 - 2 log_3 2  <= R(p) <= 5 ceil(log_3(2p+1)).
```
A word that distinguishes the two promised cases must reach this radius even if earlier probes are adaptive.

## Proof

A killed word has zero net t-exponent. Draw its t-height walk; each occurrence of a or its inverse contributes ±(2^j,3^j) at the height j where it is read. Heights may be negative. Combining by height gives a Laurent polynomial P. Multiplying it by a power of X normalizes the lowest nonzero term to degree zero; this preserves the vanishing test at 2 and the nonzero-divisibility test at 3, since denominators there are powers of 3 and p>7. Visiting the lowest and highest occupied heights and returning to the starting height uses at least twice their difference in t-letters, and realizing the coefficients uses at least their L1 norm in a-letters. Conversely, start at height zero, move upward through all degrees, insert the signed coefficient at each height, and return. This realizes exactly the displayed budget. Interpretation: the two side lengths of this staircase are different resources, not interchangeable counts.

If k=||P||_1 and d=deg P, then p≤|P(3)|≤k 3^d, so 2d+k≥2 log_3 p + k−2 log_3 k. The least latter correction for positive integer k is attained at k=2 (compare k=1 and use the derivative for k≥2). For the upper bound use a balanced ternary polynomial Q with Q(3)=p and at most ceil(log_3(2p+1)) digits, then P=(X−2)Q. Its norm is at most three times the digit count and degree is at most the digit count. Remove possible initial zero coefficients as above. The construction produces an explicit word, not just a pigeonhole existence bound. For an adaptive observer each query shorter than R(p) gets the same answer on both branches, so the first distinguishing query has length at least R(p).

## Consequence for a hidden halt time

If the first hit occurred at h and the decoder had already answered all words of length <h using the infinite branch, choosing the first prime p>max(7,3^ceil(h/2)) is sufficient: the lower bound makes all words of length ≤h agree. By Bertrand's postulate this takes only h/2·log₂3+O(1) bits in p, versus 2h·log₂3+O(log h) in the original safe numerator bound. The upper bound implies that any such scheme which agrees through h using this prime quotient family needs log₃ p ≥ h/5−O(1); the general exponential scale is necessary. This concerns the size of the hidden modulus, not runtime of finding its smallest allowable prime and not a claim of optimal leading constant.

The receipt is the shortest *named* two-rail word lost in the quotient. Compare the atlas's [local-update/global-read split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) and the [subgroup/quotient presentation duality](nemenyi-halting-finite-seeds-subgroup-quotient-presentation-duality.md): no local oracle answer revises itself, but a long enough word distinguishes the two models. This does not make the seed an explicit finite group.

## Finite replay

Exhaust normalized coefficient lists with 2d+||P||₁≤19, force P(2)=0 at the last coefficient, and use P(3)>0 to select one overall sign. There are 264 lists. For p=11,13,17,19,23,29,31,37,41,43,47,53 the exact distances are 13,11,13,15,15,17,15,15,15,15,17,17. For example p=13 first breaks at cost 11 using P=X³−X²−X−2, and p=31 first breaks at cost 15 using P=X⁴−2X³+X²−X−2.

```python
primes = (11,13,17,19,23,29,31,37,41,43,47,53)
best = dict.fromkeys(primes, 20)
count = 0
for d in range(1, 10):
    def visit(j,left,v2,v3,wt):
        global count
        if j == d+1:
            if v2 or v3 <= 0:
                return
            count += 1
            for p in primes:
                if not v3 % p:
                    best[p] = min(best[p], 2*d+wt)
            return
        for a in range(-left,left+1):
            if j in (0,d) and not a:
                continue
            if j == d and v2 + a*2**j:
                continue
            visit(j+1,left-abs(a),v2+a*2**j,v3+a*3**j,wt+abs(a))
    visit(0,19-2*d,0,0,0)
assert count == 264
assert list(best.values()) == [13,11,13,15,15,17,15,15,15,15,17,17]
```
