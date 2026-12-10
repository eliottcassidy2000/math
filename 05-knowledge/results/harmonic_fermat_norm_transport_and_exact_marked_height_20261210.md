# One marked trace element carries both the full defect and its exact height

The [fixed-anchor real trace test](https://github.com/eliottcassidy2000/math/commit/15ae54cc0aafcb2a614b9bc0e514ac2a0ca5d169) kept the rational starting vertex -4/5 and detected every odd prime factor of F_(r+1), with exact multiplicity at a single real prime over it. The same marked integral element has a sharp, uniformly bounded absolute height. It also has an exact relative norm transport, including a forced change of anchor.

Retain c_r=2 cos(2pi/2^(r+2)), K_r=Q(c_r), and use K_0=Q, c_0=0. These can be placed in one nested real tower with c_r²=2+c_(r-1). For an integer T with |T|>=2, write
```
e_r(T) = 1+T²+c_r T,     d_r = [K_r:Q]=2^r.
```
Every conjugate is strictly between (|T|-1)² and (|T|+1)², and is an algebraic integer, so the absolute logarithmic Weil height is exactly the mean of the logs of its conjugates, with no omitted finite contribution. In particular
```
h(e_r(T)) = log(1+T^(2d_r))/d_r
          = 2 log |T| + log(1+|T|^(-2d_r))/d_r.
```
For T=2 the norm is F_(r+1), but the height tends down to 2 log 2. The full defect at p is still v_p(F_(r+1)) on the marked degree-one prime in the same frame. The height is small because it is *normalized by degree*, not because any local multiplicities were forgotten. The unnormalized total is exactly log F_(r+1).

## The anchor must move under relative norm

The nontrivial automorphism of K_r/K_(r-1) sends c_r to -c_r. Consequently
```
Norm_(K_r/K_(r-1)) e_r(T)
 = (1+T²)²-c_r² T²
 = 1+T^4-c_(r-1) T²
 = e_(r-1)(-T²).
```
This is literal multiplication of the two conjugate marked comparisons, and iterates with no loss of the local ideal. If an odd prime p divides 1+T^(2d_r), the marked full-tower root has cyclotomic value -T. The lower-tower root is its square, T²; that equals -(-T²), so it is exactly the mark prescribed by the transported anchor. At T=2 this transports the selected prime pair {-2,-1/2} to the pair {4,1/4}, and continues by squaring. A prime remains split through all these real subfields and the valuation stays on the chosen restriction with the same exponent.

Starting from e_r(2), after j downward norm maps the parameter is T_j=-2^(2^j) for j>=1. In this same frame the height is multiplied exactly by 2^j while the field degree drops by 2^j. Their product stays constant; it is not possible to compare the smaller-degree chart with the original normalized height while retaining the full norm. Even at the first step the element 17-4c_(r-1) is not the fixed-anchor element 5+2c_(r-1); the first has a different marked prime locus. Treating these as the same chart would hide the transport.

This supplies a model for the distinction between a bounded-height family at growing degree and a degree-independent comparison: a canonical transported mark and sharp height can coexist, but the degree normalization must be paid for before taking norms. It gives neither a degree-independent bound for Fermat factorization nor an absolute-shtuka construction.
