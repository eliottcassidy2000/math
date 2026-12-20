# Sharp cubic transport at every odd Frobenius degree

The [exact odd-degree scalar law](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md) and [Neményi's next-bit witness](https://github.com/eliottcassidy2000/math/blob/4df166a174644e231af8ef8d7688762b5c8bd484/research/nemenyi-paley-odd-trace-optimal-scalar-modulus.md) show where a common scalar stops working. Keeping a cubic read pushes the exact boundary much further.

Let q be odd, (P_d) its trace recurrence, (b=2^s) for (s\ge1), and (d=2m+1\ge5). Define the odd cubic
```
C(x) = x P_d(b) + (x³−x) [P_d(2b)−2P_d(b)]/6.
```
It agrees with the trace at the first two positive lattice points. Its coefficients are integral, as can be seen monomial by monomial. The largest uniform modulus for *any* odd cubic approximation to (P_d(bx)) on integer x is (2^K), where
```
K = 5s+v₂((m−1)m(m+1)(m+2))
  = 5s−4+v₂((d²−1)(d²−9)).
```
For four-divisible traces, degree five has sharp cubic modulus **8192**, compared to the scalar modulus 128. Degrees one and three are already odd cubics exactly. This is a lattice transport theorem, not a claim about the realizability of all its test inputs as face traces.

In fact, for integer x other than 0,±1,±2, the exact cubic defect has valuation
```
v₂(P_d(bx)−C(x)) = K−3 + v₂(x(x²−1)(x²−4)).
```
The five excluded inputs have defect zero.

## Quintic term dominates

For the monomial x^(2j+1), its interpolating odd cubic is
```
x + (x³−x)(4^j−1)/3.
```
The difference factors in Z[x] by (F(x)=x(x²−1)(x²−4)), since its coefficients are integers and these are its five distinct roots. For j=2 the difference is exactly F. Write c_j for the trace coefficient from the scalar note. Up to factors of odd 2-adic valuation zero, c_j is the product of the j pairs ((m+h)(m-h+1)) divided by (2j)!. Let (u=v_2((m−1)m(m+1)(m+2))). Then (v_2(c_2)=u−3). For j≥3 another pair contributes at least one even factor, so (v_2(c_j)\ge u+1-v_2((2j)!)). After multiplying by (b^{2j+1}), those contributions have relative valuation at least
```
(2j−4)s + 4 − v₂((2j)!) ≥ 1.
```
Thus the quintic residue supplies the entire lowest nonzero power of two, proving the exact formula. The product F(x) is 120 times the generalized integer binomial coefficient binom(x+2,5), so its minimum valuation is 3, attained at x=3.

For optimality, if another odd cubic agreed one bit further, its difference from C would vanish mod 2^(K+1) at x=1 and 2. Any odd cubic Q satisfies Q(3)=4Q(2)−5Q(1). Its difference from C therefore vanishes at x=3 to the same precision, where C has defect of valuation exactly K. This contradiction proves sharpness.

The lattice progression 1,2,3 here is an interpolation counterpart of [Hardy's extra-bit residual test](https://github.com/eliottcassidy2000/math/blob/4f16b7e75ea724ef01f684ab90b0943a3448b1f0/research/hardy-paley-mod32-odd-extension-transport.md): promoting the cubic from an error term to a retained read moves the first obstruction to the quintic.
