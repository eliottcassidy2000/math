# Three Hasse marks force at least 242 digits at moment 41,793

This extends the [two-mark collaboration](https://github.com/eliottcassidy2000/math/blob/bafc770b6f324ba439e2b381dd571d7febde8b24/research/principia-two-hasse-marks-exact-length-94.md) in the public signed carry model. Length 242 is a lower bound, not a witness, and this model has no pinned Collatz phase.

At the critical moment furnished by [Euler's all-order theorem](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md), the digit cap is D=83586. The terminal carry has |b|≤floor(D/17)=4916 and is a nonzero multiple of 17³; by sign reversal use b=4913. Pad a shorter word on the zero end to L=241. Reverse the carry list so y_0=b, y_L=0, e_j=81y_j−64y_(j+1), w_j=(64/81)^j/81. Reversal and padding preserve the first three zero Hasse marks: equivalently they annihilate all polynomials in j of degree ≤2. The weighted sum Σw_j e_j=b.

Subtract the quadratic interpolant to w at 35,120,205. Call the residual R_j. On the first block j<35 the coefficient of the arbitrary carry y_j in ΣR_j e_j is 81R_j−64R_(j−1)≤0 for 1≤j≤34; the closing coefficient −64R_34≤0 as well. Therefore use the smallest allowed carry envelope from y_0. After the first block use the independent box bound D Σ|R_j|. Exact replay gives an upper bound in [4912.986173,4912.986174), strictly below the required 4913.

```python
from fractions import Fraction as F
L,D,b=241,83586,4913
V=(35,120,205)
w=[F(64,81)**j/81 for j in range(L)]
def R(j):
    return w[j]-sum(w[k]*prod(F(j-t,k-t) for t in V if t!=k) for k in V)
from math import prod
r=[R(j) for j in range(L)]
assert r[34]>=0 and all(81*r[j]-64*r[j-1]<=0 for j in range(1,35))
T=0
g=b
for j in range(35):
    h=max(-(D//17),-((D-81*g)//64))
    T+=r[j]*(81*g-64*h)
    g=h
T+=D*sum(abs(t) for t in r[35:])
assert F(4912986173,10**6)<=T<F(4912986174,10**6)<b
```

For the next constructive test, a three-site primitive move proportional to (c−d,d−a,a−c) on indices (a,d,c) preserves both the total and the indexed total; the indexed square moment changes by a signed Vandermonde product. In particular, consecutive sites use (1,−2,1) up to sign and move the Hasse moment at order two by one unit. This identifies a candidate exchange for extending the two-mark witness construction, not a claim that any such exchange survives the local digit cap.
