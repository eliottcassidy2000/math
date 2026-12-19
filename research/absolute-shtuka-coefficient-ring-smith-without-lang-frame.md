# Count finite-residue Frobenius lifts without constructing a Lang frame

The [finite-residue affine clock](https://github.com/eliottcassidy2000/math/blob/b4b42b4ebfe25d071cccb006427c56be5c241ba0/research/absolute-shtuka-finite-residue-coefficients-one-affine-clock.md) makes all levels compatible. For an individual requested relative degree e, there is also a direct exact test entirely in the original coefficient ring O_m=W(F_(p^m)). It retains the single ordered inhomogeneous column and applies to singular A.

Let τ=σ^m on O_(me), and solve σ(z)=Az−c with coefficients A,c in O_m. Choose a relative integral normal basis θ_i=τ^i θ over O_m, with relative trace of θ equal to one. Lift a finite-field normal basis and normalize by its unit trace. Then σ acts on coordinate words by entrywise σ on O_m followed by a cyclic convolution with coefficients in O_m: this follows since σ commutes with τ. Rather than diagonalizing that convolution, one may count all solutions with a Smith computation over Z_p in dimension mre. The following sharper route handles the untwisted m-step system first and shows exactly what information is lost by dropping the one-step constraint.

Iterate the affine equation m times to obtain τ(z)=Bz−d, where B=σ^(m−1)(A)···σ(A)A and d is the ordered accumulated translation. In the trace-one relative basis this iterated system gives z_(i−1)=Bz_i−d. Its solutions at degree e are in bijection with
```
(B^e−I)x=(I+B+…+B^(e−1))d mod p^k
```
over O_m by the same elimination as in the [constant-coefficient Smith law](https://github.com/eliottcassidy2000/math/blob/f49813e57472719c5facdd4010769892d4bb8d49/research/absolute-shtuka-cyclic-frobenius-smith-and-solution-count.md).

**One remaining semilinear read.** On these iterated solutions define G(z)=σ^(-1)(Az−c). It preserves the solution set because the iterated equation is exactly G^m(z)=z; thus G^m=1 there, even if A is singular. Let λ_i be the coefficient of θ_0 in σ^(-1)(θ_i). For the word z_i(x) obtained from the backwards recurrence, the first coordinate of G is
```
g(x)=Σ_i λ_i σ^(-1)(A z_i(x)−c).
```
It is affine and semilinear in x over O_m. The true solutions are exactly the x that satisfy the Smith return equation **and** g(x)=x. Indeed agreement at coordinate 0 implies agreement of the whole word on the iterated solution set. This is a system of two marked equations on rm unknown Z_p coordinates, using the original coefficient ring plus the known relative-basis conversion row λ. Express the two maps in any integral Z_p basis of O_m and put their stacked linear part into Smith form. The transformed forcing gives solvability and the usual power-of-p count; no Lang frame or tower-wide coordinate choice is required for this comparison.

**Why the extra read matters.** Already e=1, A=1 and c=0 show the size of the trap: the m-step equation modulo p^k fixes all p^(mk) Witt values, while the original σ-fixed equation has p^k solutions. The correction is the named action on the return solutions, not any extra determinant. This finite test does not assert an arithmetic Frobenius across primes or a height estimate.
