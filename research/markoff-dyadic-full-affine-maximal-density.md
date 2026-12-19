# Which critical values maximize the full dyadic affine density?

Start with the [complete four-carrier affine census](https://github.com/eliottcassidy2000/math/blob/a5af6d073e01e55307ccb8060d59f93cd9c622fc/research/markoff-hurwitz-dyadic-full-affine-count.md) for m≥2 and put E=2^m, s=m+1. The normalized density means lim_(k→∞) 2^(-2k) times the number of affine solutions modulo 2^k. It is maximized only on the positive-product carrier, where
```
D = -(a−1+E)/(2^(m+3)(1+E))
```
must be integral. The maximum is
```
2^(m−1+floor(s/2)) times (3/2 if s is even; 2 if s is odd).
```
It is attained exactly when D=0, or D has even valuation h, its odd unit part is 1 mod 8, and h≥s−3. In particular, the delayed plane shares its maximal density with up to two square branches whose valuation lies below activation. The other three carriers have densities at most 3·2^(m−2), 2^(m−2), and 2^m respectively, strictly below the maximum (s≥3). Positive-product values not divisible by the primary scale have zero density.

Proof. In the normalized positive carrier, the unit plane coefficient can be absorbed into U, leaving W²−2^s UV=D. Write a_i=Pr(W²≡D mod 2^i). Conditioning on v_2(U) gives the limiting density in this chart exactly
```
2^(s−1) Σ_(i≥s) a_i.
```
For a finite modulus 2^k with k>s the sum stops at i=k−1, with the additional term 2^s a_k for U zero modulo 2^(k−s), which tends to zero. The density in the original affine space is then multiplied by 2^(m+3)/16.

For h=v_2(D)≥s, compare the square register to D=0. If h is even, the zero-target sum after index h is 2·2^(−h/2); an odd unit 1 mod 8 gives exactly the same sum, and the other unit classes give strictly less, by the [dyadic square register](https://github.com/eliottcassidy2000/math/blob/77731ccb84d7346ae3254999a385afe31c082d1c/research/markoff-local-square-product-dyadic-gate.md). If h is odd the nonzero target contributes nothing after h. The zero-target sum evaluates to the stated maximum after rescaling (split by parity of s).

For h<s, odd valuation gives zero. If h=2i and the unit is 1 mod 8, the square probability register starting at s has sum 2^(−i) times 2, 3/2, or 1 as s−h equals 1, 2, or 3, respectively. These yield exactly the resonant density for the corresponding parity of s. For s−h≥4 the sum is 2^(−i)·2^(3−(s−h)), yielding the strictly smaller density 2^(i+2). Other unit classes strictly decrease the sum at every one of those offsets. This proves the complete maximizer criterion.

This is the local density of one triangular family from the attached paper and does not imply a global integer point-count or a uniform result for other exponents.
