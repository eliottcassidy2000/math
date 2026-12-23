# All-stride base-five maximum fiber: autocorrelation removes the remaining gap

This completes the maximum-multiplicity part left open in [the reflected-power profile spectrum](littlewood-reflected-power-sum-fiber-multiplicity-spectrum.md), using the same Cauchy–Schwarz mechanism as [all-even repunit convolution](littlewood-alternating-repunit-even-autocorrelation-maximum.md). It is stronger than counting the signed half-word bank alone.

For odd b≥5, B=b^h, put V=v2(B−1), Q=(B−1)/2^v where v is the extra dyadic depth available beyond B+1 (clamped at V). Write S=(B−1)/(b−1). The weighted sum of two h-bit binary words is the convolution of the digit mask U with itself in Z/Q. Complement symmetry U(t)=U(S−t) implies every maximal fiber is the central autocorrelation at t=S, and it is unique unless U has a nontrivial period. For Q≥3, the primitive Fourier coefficient product_i(1+ζ^(b^i)) is nonzero, because gcd(b,Q)=1 and no primitive Q-root equals −1. Therefore central maximum is unique for Q≥3; Q=1 is trivial; Q=2 has equal residues for a nonempty binary word mask in odd radix. This treats **every** depth and stride at once. As before, periodic-block max equals true maximum of arbitrary binary Cantor fibers, by repeating first 2h digits of the differences.

At the central fiber, sum-word coefficients c_i∈{0,1,2} satisfy C−S divisible by Q. Their deviations d_i=c_i−1 now lie in {-1,0,1}, not the wider {-2,...,2} bank controlling pair collisions. Normalize by B−1. Every such deviation is a dyadic number in [−1/(b−1),1/(b−1)] whose centered b-multiplication orbit stays in the same narrow interval.

### Base five, all strides

For b=5 the half-width is 1/4. Any dyadic denominator ≥8 has a 5-multiplier orbit containing an antipodal pair (at modulus2^a, 5 generates 1+4Z, and a≥3). Such a pair cannot fit into the interval of width 1/2 unless it consists of the two endpoints ±1/4, which have denominator 4. Thus the normalized central deviations are exactly 0 and, when v≥2, ±1/4. The latter are the all−1/all+1 half-words; no other sum word can join the central fiber, regardless of the stride's dyadic valuation.

It follows that for b=5, EVERY h, the maximum fiber size is
```
2^h       for v=0,1,
2^h+2     for v≥2.
```
In the multiplication tower M^k, v=min(V,k−1) (M=5^h+1 has 2-adic valuation1). Thus M² may already introduce new collisions but does not enlarge the maximum; M³ is the first maximum increase, and the maximal size remains fixed all the way through the final stabilization at M^(V+1). The unique largest fiber (except the h=1,Q=2 tie at v=1) is exactly the all-one central block with its two extremal all-zero/all-two companions once v≥2.

Direct convolution over ternary sum words for h=2,4,6,8,10 and every available dyadic depth independently confirms the formula; e.g. at h8 the maximum sequence is 256,256,258,258,258,258. Thus the very many additional dyadic depth levels do not create a deeper *maximum multiplicity* anomaly.

### Other classified radices

At b7 even stride the central narrower signed arc admits only ±1/8 (depth3) and zero, recovering the maximum 2^h+2 at M⁴. At b>=9 qualifying Fermat-shaped or Mersenne-shaped radices the narrower width admits only the maximal-depth normalized phase ±1/2^t and zero (the next value ±2/2^t exceeds 1/(b−1)). The maximum therefore increases only at the last step M^(t+1). Nonqualifying radices remain rigid. The previous spectrum result still supplies all periodic histogram data for b>=7; the exact even-stride b5 **full histogram** (not maximum) remains a separate problem.

The distinction is structural: pairwise collisions see the difference of two sum words (alphabet [-2,2]); extremal fiber sees the difference from its central word (alphabet [-1,1]). The latter is controlled by autocorrelation even when higher dyadic layers create many new noncentral pairs.

Archive joins: [central-binomial arithmetic edge](https://github.com/eliottcassidy2000/math/commit/8f9a8cc715ad36ea8f67272e95957befe40504e6), [signed carry spectral energy](https://github.com/eliottcassidy2000/math/commit/56d952beb779cf4d68eb234bd1a06cd0ba3c8b0c), [balanced quinary nine-coordinate cover](https://github.com/eliottcassidy2000/math/commit/b5292bd1ee5927ae7386fc89a91b5dfbb2f6c77). This is an exact maximum-fiber theorem, not a pi-tail approximation or Fermat-prime cutoff.
