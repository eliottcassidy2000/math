# The positive-offset moment barrier for regular affine observer roots

2026-12-26. Generalizes the fixed-block hidden-digit tail law to nonuniform sheet sizes, arbitrary 2-adic intercepts, and arbitrary positive selections. It does not apply to every continuous observer, and does not settle ordinary Collatz.

Let C_c(x)=x/2 on even x and (3x+c)/2 on odd x, c a fixed odd ordinary integer. This is Haar preserving and ergodic, because its parity map is the compatible permutation of low input bits (the map is 2-Lipschitz and conditioned on either parity the output is Haar), conjugating it to the binary right shift.

Let D:Z_2 -> Z_2 be continuous, valuation-preserving (including D(0)=0), Haar preserving, and let DT=C_c D where T has literal even branch and odd branch (3x+B(x))/2. In the first-moment statement assume B is positive ordinary odd integer-valued on Haar-almost every odd input; for the height statement alone it is enough that this holds on positive odd integer inputs.

## 1. One locally expanding affine root forces a divergent first moment

Suppose there is an odd 2-adic x_0 with D(x_0)=-c/3, and D is affine on an entire dyadic ball U around x_0:
```
D(x) = alpha x + beta,  v_2(alpha)=-r, r>=1.
```
The intercept beta may be any 2-adic compatible with the map, and alpha may have any odd unit factor.

Set y=C_c(D(x)) and K=-alpha^(-1)(3 beta+c)=3x_0. Then y is affine on U, centered at zero and expanding Haar scale by 2^(r+1). For each sufficiently large d, the slice U_d={x in U:v_2(y)=d} has Haar mass 2^(-r-d-2). Since D preserves valuation, T(x)=2^d z and y=2^d w with z,w odd. Substitution gives
```
B(x)+K = 2T(x)-3x+K
       = 2^(d+1) (z-alpha^(-1) w).
```
The bracket is odd, because alpha^(-1) is even. Thus the exact valuation v_2(B+K)=d+1 is forced regardless of which sheet T chooses. This uses no affine assumption on the target sheet.

Let a=-K and q_j=(a mod 2^j)/2^j in [0,1), and a_j its j-th digit. The least positive integer of exact required valuation is
```
b_d = (a mod 2^(d+1)) + (1-a_(d+1)) 2^(d+1).
```
It is positive odd, since K=3x_0 is odd. The binary recurrence q_(j+1)=(q_j+a_j)/2 gives the exact identity
```
b_d / 2^(d+1) = 1 + 2(q_(d+1)-q_(d+2)).
```
Consequently the sum over ANY consecutive bank d=D0,...,L equals L-D0+1+O(1), with absolute error <2, even if K is a nonrational 2-adic. Since B(x)>=b_d almost everywhere on U_d, dividing by the Haar mass of odd inputs gives
```
E[B(x) 1[x in U, D0<=v2(C_c D x)<=L] | x odd]
 >= 2^(-r) (L-D0+1-2).
```
Thus the first moment is infinite. On finitely many disjoint regular expanding root balls the coefficients 2^-r add. For fixed r-bit deletion there are exactly 2^r such equal-size sheets, recovering the truncated-mean lower coefficient one. This lower bound is independent of any particular selection or cycle structure.

The same argument supplies a height obstruction without almost-everywhere integer-valuedness. At least infinitely many d have b_d>=2^d, since otherwise the telescoping sum above would eventually be <=(L-D0+1)/2+O(1). The slice U_d is a residue class modulo 2^(d+r+2), so choose its least positive integer x_d. It is odd and <=2^(d+r+2), and the x_d for different d are distinct. On those infinitely many d,
```
B(x_d)/x_d >= 2^(-r-2).
```
In particular B cannot be o(x) on all positive integers.

## 2. Hidden states forbid any regular isometric patch

Add the assumption that D is locally affine with nonzero 2-adic slope on the complement of a Haar-null set, and B is ordinary integer-valued almost everywhere on the odd domain. No common memory length or common slope is assumed. If T is not Haar preserving, then every local affine patch of D must expand with exponent r>=1. In particular, any regular affine preimage of the root -c/3 is an obstruction under section 1.

Proof: partition the open set of regular affine points into countably many disjoint dyadic chart balls. On a chart of slope alpha with v2(alpha)=-r, pushing forward the restricted Haar measure gives density 2^-r on its image. Haar preservation implies every r>=0. The sum of these densities over charts equals 1 almost everywhere, since the omitted domain is null.

T is nonsingular for Haar: its even branch is affine, and its odd branch is a countable partition by the ordinary integer values of B, on each of which T is the restriction of a fixed affine map. The preimage of a null set is thus null. For almost every x both x and T(x) are regular affine points of D. By continuity of T, their charts can be compared on a small ball. Semiconjugacy then expresses T on that ball as affine; on odd x the coefficient must be exactly 3/2, otherwise the affine function 2T(x)-3x would take countably many ordinary integer values only on a null set. Comparing slopes gives alpha(x)=alpha(T(x)). On even x the same equality follows from the literal even branch and the base even branch. In particular r is invariant along almost every T step.

Let E_r be the union of D-images of the regular chart balls of exponent r. If y is in E_r outside a null set, it has a regular preimage x with that exponent for which the preceding comparison holds. Indeed null subsets of each regular affine chart have null images. Thus C_c y belongs to E_r almost everywhere on E_r. Because C_c is Haar preserving and ergodic, E_r is null or conull. Any nonempty regular chart has positive image measure, so its E_r is conull.

If an isometric patch exists (r=0), E_0 is conull. At almost every target a single r=0 preimage already contributes the full density 1; there can be no further regular preimages. The chart partition provides a measurable inverse on this full-measure bank. Since T is nonsingular, DT=C_c D and D_*mu=mu imply D_*T_*mu=mu, and almost-everywhere injectivity of D gives T_*mu=mu. This contradicts a hidden-state non-Haar law. Hence in the locally affine almost-everywhere class a non-Haar countermodel cannot contain even one isometric open patch.

The finite-first-moment and uniform-sublinear frontiers in that class therefore require **every** preimage of the affine root -c/3 to be outside the regular affine locus. It suffices to hide the root in a null exceptional set; no claim is made that this necessary condition is sufficient. With infinitely non-affine (for example digit decimation) observers one must find a different obstruction.

## 3. Replay and links

Exhaustive check of the telescoping bit identity on odd residues modulo 2^12 and banks d=0 through L for L=1,...,9 verifies 110,592 terms. All error sums differ from their bank length by <2, as proved above.

- [Fixed contiguous-block deletion and least-positive slope](https://github.com/eliottcassidy2000/each-problem/commit/1590237df3d6517d623a9e727111964f874bc338): the constant one is the sum of local weights over a full fiber; the present proof removes uniform sheets, rational intercepts, and target-affine restrictions.
- [Positive offsets and hidden-state attractor](https://github.com/eliottcassidy2000/math/commit/990d8bc1227c8e75a69fa1961aee965800efaf27), [causal threshold](https://github.com/eliottcassidy2000/each-problem/commit/e96ca7aaa14563d6c9757c0560fa9331fd92a872), and [infinite-bit positive-input divergence model](https://github.com/eliottcassidy2000/each-problem/commit/7284048106d4d2fb9b36b83530597f62ed031f32): distinct hypotheses about offset integrality, regularity, and physical growth. The new root obstruction does not pretend to encompass the last nonaffine model.
- [Guarded pumping memory](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/collatz_guarded_pumping_memory_20261004.md): retain a named target valuation, not only observed word counts.
- [Eighth-grid saturation](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/mixed_prime_2357_exact_eighth_saturation_39_over_2_20261214.md) and [thin-shore signed differences](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md): the least admissible lifted residue and its signed value matter, not merely occupancy of all sheets.

No fixed-offset +1 Collatz descent is established. The new restriction is on the possible architecture of a generalized hidden-state counterexample with small positive integer offsets.
