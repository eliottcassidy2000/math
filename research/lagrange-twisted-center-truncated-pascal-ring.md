# A truncated Pascal ring improves the exponent-capped twisted center

[The rotating cyclic-block construction](https://github.com/eliottcassidy2000/math/blob/b0984cdf30e7ca04424239979583547d453d4f8d/research/lagrange-twisted-triangles-exponent-capped-center-bank.md) saves central bits at exponent 64. The overlapping Pascal triangles give a smaller construction and already save bits at exponent eight. This concerns variable marked squares; it does not improve the [involutive-mark minimum](https://github.com/eliottcassidy2000/math/blob/22c70197016406231e34300a061378e37e4ab848/research/shannon-twisted-triangles-involutive-minimum-and-marked-center-rigidity.md).

Let m=2^s and 2≤e≤s+1, put r=2^(s−e+1), and use the additive center C=(Z/2^e)[X]/(X^(r+1)). Write J for multiplication by 1+X, a unit since X is nilpotent, and let w=1. The binomial identity gives
```
(1+X)^m - 1 = 2^(e−1) X^r  in C.
```
Indeed v₂(binomial(2^s,j))=s−v₂(j) for 1≤j≤m: use j·binomial(2^s,j)=2^s·binomial(2^s−1,j−1), with the latter binomial odd by (1+X)^(2^s−1)=1+X+⋯+X^(2^s−1) mod 2. For 0<j<r, the valuation is at least e; at r it is e−1. Higher terms vanish by truncation. Therefore z=2^(e−1)X^r is a nonzero involution fixed by J and J^m w=w+z. The first r+1 consecutive elements J^j w generate C: their polynomial coefficient matrix is triangular with diagonal 1. Since r+1≤m, the named triangle products generate the whole center.

With the same marked triangle construction, set each first square to z+2J^i w and the other two to the identity. The center costs exactly e(r+1) bits in this construction. At exponent eight this is 3(m/4+1) bits, less than m+1 for m≥16. At exponent 64 it is 6(m/32+1) bits for m≥32. This is the disappearing-interior mechanism of Rule 90 in a truncated Pascal bank: one leading term survives at the threshold determined by the modulus, and one additional nilpotent condition makes that surviving term a shared, fixed bit.

This is an upper bound under the exponent cap, not a matching lower bound or an ordinary Aut transition.
