# The actual Dujella curve's unconditional dyadic Smith law

Combine the [full marked 2-adic image certificate](https://github.com/eliottcassidy2000/math/blob/2303759be590168a9ed4aa2549ce68185e74b10b/research/connell-dujella-maximal-two-adic-image-via-three-isogenies.md) and the [fixed-determinant law](https://github.com/eliottcassidy2000/math/blob/115807003af0cffeb22f5d9ca7e09ae875786d99/research/marked-two-adic-frobenius-exact-smith-law.md). Let e≤f be the exponents of its good-prime 2-primary group. Averaging over the determinant gives the following law in natural prime density (equivalently Haar measure on the actual image):
```
Pr(e=1)=3/4;  Pr(e=2)=3/16;
Pr(e=k)=(15/16)2^(−4(k−3))/16              for k≥3.
Conditional on e=1 or 2:  Pr(f≥3+j)=2^(−j)   for j≥0.
Conditional on e=k≥3:     Pr(f≥k+j)=(9/15)2^(−(j−1))  for j≥1.
```
Here the displayed mass for k≥3 is intentionally stated as (15/16) times its tail 2^(−4(k−3))/16; the e≥3 mass is exactly 1/16.

**Derivation.** In the unconstrained determinant version of the marked stabilizer the four entries of F−I are independent additive Haar elements: the first column is divisible by eight and the second by two. All such matrices F are invertible, since they equal I mod 2, and normalized Haar on the marked group gives this uniform coordinate measure at each truncation. The minimum valuation tail for k≥3 is 2^(8−4k); the first two masses follow by counting when the even column first becomes divisible by 4 or 8. For k<3 the old determinant-conditioned geometric tail is independent of the determinant and can be averaged directly. For k≥3 and e=k the primitive normalized matrix is uniform among 15 nonzero binary matrices. Six are invertible, nine are rank one. At a rank-one residue an odd partial derivative of the determinant gives the geometric continuation. At any fixed precision all conditions are conjugation invariant and finite Chebotarev on the actual image applies.

Two consequences distinguish tail size from average group size. The density of **balanced** primary groups, e=f, is (1/16)(6/15)=1/40. The expected log-base-two primary size in this limiting law is finite, as calculated next.

For e≥3, E[f−e | e]= (9/15)·2=6/5. The conditional mean of e there is 3+1/15=46/15. Thus E[e]=1+1/4+1/15=79/60; E[f]=(15/16)·4+(1/16)(46/15+6/5)=241/60. Hence E[e+f]=16/3. In contrast E[2^(e+f)] is infinite already on e=1, since the geometric f tail loses exactly the same factor that exponentiation gains. This last statement implies that the averages of the actual 2-primary **order** over good primes tend to infinity: each finite truncation has the model mean by finite-level prime equidistribution, and the truncation means are unbounded. It does not assert convergence of the actual averages of e+f to 16/3, since that would require a uniform-integrability bound beyond fixed-precision Chebotarev.
