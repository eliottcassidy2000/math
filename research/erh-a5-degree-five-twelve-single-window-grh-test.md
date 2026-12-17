# One two-resolvent square window detects Dedekind GRH for an A5 field

Let L/Q be Galois with group A5. Let F₅ and F₁₂ be the fixed fields of a point stabilizer A4 and a cyclic subgroup C5. For rational p unramified in L, let w(p) be the **sum** of the numbers of degree-one ideals above p in these two fields. Then Dedekind GRH for ζ_L is equivalent to the existence of C such that, at every sufficiently large perfect square x,
```
Σ_(x<p≤x^(√e); p good) w(p)/p ≥ 1 − C log(x)/√x.
```
This is one positive window, not a test of individual named Frobenius classes. It uses degree 5 and 12 fields only; it is equivalent to the conjecture for this extension and does not prove it.

## Exact zeta identity

For the [A5 rational-class mark table](https://github.com/eliottcassidy2000/math/blob/c6c05f540bab2bff4035b6f216c85534519adb6d/research/erh-rational-frobenius-hard-windows-dedekind-only-and-a5-minimum.md), multiply the order-one inverse row by 60:
```
χ_regular = −8 χ₁ + 4 χ₅ + 2 χ₆ + 3 χ₁₂.
```
It is an identity of permutation characters, including as functions on the two distinct order-five classes. Artin induction and multiplicativity give the exact Dedekind identity
```
ζ_L ζ_Q^8 = ζ_F₅^4 ζ_F₆^2 ζ_F₁₂^3.
```
It includes the ramified factors because the character identity restricts to every inertia subgroup and trace on invariants is an averaged character value. Here F₆ is fixed by the normalizer D₁₀ of C5, and F₁₂/F₆ is quadratic. Thus ζ_F₁₂/ζ_F₆ is an entire nontrivial Hecke function. If ζ_F₅ and ζ_F₁₂ have no zeros in Re(s)>1/2, neither does ζ_F₆; the displayed identity then excludes any such zero of ζ_L. Conversely L/F_i is Galois and [Aramata–Brauer](https://matwbn.icm.edu.pl/ksiazki/aa/aa24/aa2438.pdf) makes ζ_L/ζ_F_i entire. This proves equivalence to GRH for the product Z=ζ_F₅ ζ_F₁₂. Ordinary functional equations supply symmetry about the critical line.

## A single positive window for the product

The Euler expansion of log Z has first-power absolute-degree-one prime terms w(p)/p^s, with all other terms holomorphic on Re(s)>1/2 after excluding finitely many ramified rational primes. This does not require either observation field to be Galois. The product has a pole of order two, so the centered reciprocal sum subtracts 2 log log x, and the window from x to x^λ has main term 2 log λ. Its centered endpoint error tends to zero by the fixed-field hard-window estimate; the same follows directly by summing the degree-one estimates for the two fields. The factor √e therefore normalizes the window to unit main mass.

Apply the [one-sided square-mesh proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8770d9eaef60b51f071ff1c7b452db6c1ac6e81a/research/erh-split-prime-critical-window-one-sided-grh-perfect-squares.md) to this nonnegative weighted prime sum. Its steps do not require Galois symmetry: the bounded coefficient w(p) permits the same mesh interpolation, and dilation telescopes the one-sided bound to an upper bound O(a exp(−a/2)) on the centered endpoint in a=log x. Integration by parts gives its Laplace transform F the identity zF(z)=log[z² Z(1+z)] plus a remainder holomorphic in Re z>−1/2. Landau's nonnegative-tail argument goes through with exactly the same sign: at a real off-line zero the logarithm tends to −∞ and z<0, so the endpoint transform tends to +∞, incompatible with the transformed positive majorant minus the endpoint. A nonreal off-line zero whose real part forces the abscissa cannot avoid the real-point obstruction either. Conversely GRH for both factors supplies the prime-ideal explicit-formula error and partial summation gives the asserted O(log x/√x) window bound.

The useful distinction is between the bank for **all rational class counts** and the bank for this **single analytic decision**. The latter need not invert the whole class table; it needs a positive series whose zeros cover those of the degree-60 field.