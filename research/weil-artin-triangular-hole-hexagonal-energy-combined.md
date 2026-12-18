# The triangular hole and the full Fourier hexagon combine

The [triangular-hole separator](https://github.com/eliottcassidy2000/math/blob/b0578bb1d07301db8d14ed7fdb5231a79b5e6108/research/littlewood-artin-many-harmonics-triangular-hole-bound.md) uses the actual missing phase region. The [hexagonal Rayleigh localizer](https://github.com/eliottcassidy2000/math/blob/c15ce7fa0403a0fb1272f7fdc725b1af898aa53b/research/weil-artin-hexagonal-localizer-horizon-constant.md) uses the actual bank of measured Fourier modes. The two improvements concern different objects and therefore compose without a new moment. For a unit lattice array supported in the hexagon H_floor((k−1)/2), write E for half its total squared nearest-neighbor difference energy (the two coordinate directions). Whenever 0<E<3/2,
```
4π−T_k ≤ 2 arccos(1−E) + 2 arccos(1−E/2).
```
In particular
```
limsup_{k→∞} k(4π−T_k) ≤ 8(1+√2) ≈ 19.3137.
```
The earlier individual bounds in the same normalization were 4(1+√2)π≈30.34 using the triangular hole and a tensor-product bank, and 16√2≈22.63 using the full hexagon and a square hole. The independent construction supplies the same lower asymptotic coefficient 4π as before. No claim is made that the leading coefficient has been found.

## Exact composition

For a realized normalized horizon T define g=4π−T and set A=2π−x, B=2π−y for clock residues x,y∈[0,2π). Then A+B≥g on the physical support. For 0<c<2π/3, set
```
L=cos(A−c)+cos(B−c)−1−cos c.
```
As proved in the triangular-hole note, L≤0 on A+B≥2c+2 arccos((1+cos c)/2). In brief, for L>0 both A and B belong to (0,2c) since their individual cosines must exceed cos c, and no wrap component lies in (0,2π]. Writing s=(A+B)/2−c and d=(A−B)/2 gives |s|+|d|<c; if s≥arccos((1+cos c)/2), then 2 cos s cos d≤1+cos c. Both cosines cannot be negative at once.

Multiply L by the square modulus of the Fourier polynomial given by the normalized hexagonal array, evaluated at (A−c,B−c). This bank has hex radius at most 2 floor((k−1)/2)+1≤k. The differences under the two unit coefficient translations give the constant term of the new product exactly as 1−E−cos c. (The A,B coordinates are a simultaneous sign reversal and fixed translation of x,y, and preserve the hex norm.) For c>arccos(1−E) this constant term is positive, inconsistent with its expectation on the physical support when g exceeds the separator cutoff. Let c decrease to arccos(1−E); the restriction E<3/2 ensures c can stay below 2π/3. This proves the finite inequality.

For R=floor((k−1)/2), choose the exact rational coefficients proportional to max(0,3R²−4(a²−ab+b²)). The elliptical Riemann sum already proved gives R²E→4, hence k²E→16. Applying the arccos limits produces 8√2+8. Both the finite grid check and asymptotic argument apply to continuous correlated positive clocks.

## Archive transfers

- [Missing-square energy](https://github.com/eliottcassidy2000/abstract-structures/blob/a2b0419d018b293d649c8b0cf235e5eea2e3bac1/abstract-concepts/hexagonal-phase-clock-missing-square-energy.md): its Rayleigh step is unchanged after replacing the square separator.
- [Reflected slack](https://github.com/eliottcassidy2000/abstract-structures/blob/c740e221b481b402a84f62085d035e72ba6a618f/abstract-concepts/positive-clock-sum-port-and-reflected-slack.md): the named sum cut is precisely what turns an empty square into an empty triangle.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the marked mixed seam is retained twice, once as a physical inequality and once as a hexagonal frequency constraint. The two marks are not interchangeable.

This is a local clock bound, not a spectral divisor or arithmetic result.
