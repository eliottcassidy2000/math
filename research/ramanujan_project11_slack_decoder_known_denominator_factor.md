# A known denominator factor shrinks the Project 11 slack decoder

Continue the [error-locator floor-sum decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52b6d0981068f1dce4953852552ecbca998a0f87/sources/project11-slack-error-locator-floor-sum-decoder.md). All its assumptions and digit trimming remain in force: V=c/Q, Q=mc+d with 0≤d<m, 1≤Q≤X, Q is a unit at the reported places, and the bad effective packet modulus product is bounded by B. Let r mod M be the combined reading for V. The new input is a **known divisor G of Q** (e.g. a fixed source base prime and a known lower bound for its exponent). Then the same decoder works under the weaker certificate
```
B² floor(X/G)(m−1) < mM.
```
This is a height reduction, not a change to the packet precision. It does not assume G divides d, and it keeps the factor m in the CRT modulus.

## Keep the exact canonical remainder

Let b be the actual error locator product and write Q=G W. Put L=mM and a=G(1−mr) mod L. The point (q,z)=(bW,bd) lies in
```
1 ≤ q ≤ B floor(X/G),   0 ≤ z ≤ B(m−1),   z ≡ a q mod L.
```
Indeed a·bW−bd is congruent to bm(c−rQ) mod L and this vanishes by splitting good and bad effective moduli. For any two rectangle points, their determinant is a multiple of L and its absolute value is at most the displayed area bound; strict inequality forces collinearity with the true point. Consequently any point yields the same
```
V = (G q−z)/(m G q).
```
To find a point, use exactly the original two floor sums and binary search, with the new horizontal length and new slope a. In particular one may not simply divide the denominator and then treat the remainder as the canonical remainder for W: it is the original d, and the slope retains G mod mM. If no nontrivial common factor is known take G=1 to recover the earlier decoder.

## Literal example

Use the original example's places and precisions (25,49,11,17²,19) and again add 9 to the raw mod-49 slack. Take m=17, Q=3^12=531441, c=31261, d=4, with X=3^13 and known G=3^10. Trimming at 17 loses one digit and gives M=4352425, r=306246. The old area is 61247512368, which exceeds mM=73991225; the reduced area is 1037232. The new slope is 13758006 and the first rectangle point is (441,196). The recovering ratio is 31261/531441. Direct checking: let a=13758006, L=73991225, then the least residue of a·441 mod L is 196, and no q in 1,…,440 has residue at most 784. The upper bound on the new q is 1323 (not the unscaled B X).

This recovers a normalized rational coordinate conditional on the known denominator divisor and error premises. It does not infer the base prime, establish the original simultaneous Lean cutoffs, or construct an absolute shtuka.
