# A factorial zeta formula and pole obstruction for symmetric pencils

The [quartic three-curve formula](https://github.com/eliottcassidy2000/math/blob/72cf87528bab34511a5ecd04e6527662b2b0c717/research/quartic-root-free-pencil-s4-three-curves-exact-count.md) proves the Boolean report's eighth power is the first rational power in degree four. Here is an all-degree formula and exact exponent for a geometrically S_d pencil; it keeps the rationality claim separate from the selected Roth denominator.

Start with a connected degree-d separable cover of a projective parameter line over F_q, with geometric monodromy S_d. Remove every geometric branch value, leaving the open U. For each 0≤k≤d let Y_k over U be the finite étale cover of **ordered k distinct roots** (Y_0=U). If r(c) roots of the fiber over c are rational over F_(q^n), the number of rational points in Y_k over c is (r(c))_k, since each position of an ordered tuple must be fixed separately. The exact inclusion–exclusion identity is
```
  1[r(c)=0] = Σ_(k=0)^d (−1)^k (r(c))_k/k! .
```
Sum over parameters and exponentiate the defining zeta series. On the unramified open,
```
 Z_free(T)^(d!) = product_(k=0)^d Z_(Y_k)(T)^((−1)^k d!/k!).
```
The factorial division cannot be replaced by a count on unordered k-subsets: a rational subset can be permuted nontrivially even when not one member is rational. This is the cycle-level distinction that the quartic pairing curve helps encode.

Every Y_k is a geometrically connected smooth open curve (S_d is transitive on ordered distinct k-tuples); its zeta function is rational with a simple pole at T=1/q. For example this follows by compactification and the standard Weil bounds for the smooth projective model; the deleted closed points contribute factors 1−T^e and do not affect that pole. Thus the singular exponent of Z_free at T=1/q is D_d/d!, where
```
D_d=Σ_(k=0)^d (−1)^k d!/k!
```
is the derangement number. A finite set of restored branch parameters or excluded endpoint conditions multiplies the displayed d!-th power by a rational function with all zeros and poles on the unit circle: at each closed parameter the acceptable degree multiples are a periodic function of the residue-field extension degree, determined by a finite permutation, and inclusion–exclusion over its cycles gives precisely such factors after clearing the divisors of the cycle lengths. For branch fibers or the removal of endpoints rational over the base, the same ordered-tuple identity on the finite reduced fibers clears all denominators by d!, without invoking a general periodic-series assertion. Hence the exact singular exponent survives the endpoint correction.

The pole alone forces the least rational exponent to be a multiple of d!/gcd(D_d,d!), and the displayed expression supplies d!. It is **not** always d!: in degree four the lower bound is 8 and the smaller curve formula attains it. Thus the proof establishes a degree-uniform factorial upper bound and a sharp necessary divisor, not a claim of universal equality. In degree five D_5=44, so the lower bound is 30 and the factorial expression gives 120; deciding whether the lower bound 30 is achieved requires controlling the non-leading Frobenius factors, not just the pole.

For standard zeta facts see [the curves chapter of the MIT number-theory notes](https://www-users.cse.umn.edu/~brubaker/docs/mit/785notes.pdf#page=105). The [affine Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-frobenius-fixed-points-price-root-gate.md), [Witt carrier translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), and [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguish local reports from an actual geometric object. The [24 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/24) is only an archive cue. The [balanced widths](https://github.com/eliottcassidy2000/math/blob/a8fa2ad913862500c6e6c1d464bd8ff52707b8e6/research/weil_signed_odd_prime_moments_balanced_exact_small_widths.md) similarly distinguish the available representations from the requested observables, using a separate finite mechanism.
