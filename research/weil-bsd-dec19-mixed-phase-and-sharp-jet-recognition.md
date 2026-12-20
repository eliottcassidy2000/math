# Two marked seams in the December BSD rank manuscript

Source: the [pinned December 19 LaTeX manuscript](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex), Chapter 1 (especially its proof sketch), and the [release's Lean scope guide](https://github.com/openai/math/blob/main/lean/docs/386.md). This is a working reading note and two exact local comparisons, not independent verification of the manuscript or Lean. The statement claimed over Q is equality of ranks; the general leading coefficient is not determined.

## What the method is trying to do

* From points to vanishing, the paper translates flags by known independent Mordell–Weil directions. The row and column bounds must apply to the *same* family of flags, giving in the limit 2m ≤ W ≤ m+Q. Prime-power coincidences on common quotients produce Q. The triangular weight (L−j log p) counts overlap of two windows in log-frequency. The Frobenius recurrence supplies the trace at that lag, and the explicit formula, under the analytic input used by the manuscript, identifies the limiting sum with analytic rank.
* From vanishing to points, the paper varies mixed degrees while holding two ordinary degrees fixed. The claimed quadratic dimension loss gives a Gram construction. A second-moment estimate is needed to attain rank 4r; knowing the expected matrix alone does not do this. The paper then compares quaternion actions and uses arithmetic height and reduction to force a nonzero dual subspace to be supported on jets at a point. Rationality and independence are separate steps. The argument in the sketch uses a common section and a divergent sum over primes, not a prime-by-prime search for one rational point.

## Bridge 1: local trace recovery does not supply a mixed phase

For a good prime p and j≥1 the usual normalized local datum is A(p^j)/p^(j/2)=2 cos(jθ), as used in Chapter 1. A single Paley-derived trace and p recover this scalar sequence by the second-order recurrence. This connects to the existing [fixed-edge trace table and odd-unicycle erasure theorem](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md): within its finite-field family, the erasure theorem can recover an input to the scalar recurrence, not any cross-prime phase or a height estimate.

**Exact two-phase toy law.** Let u,v be unit quaternions with fixed real parts a,b strictly between −1 and 1. Put β²=1−a², δ²=1−b². If the unit imaginary axes have dot product ρ, then
```
Re(uv) = ab − βδρ,
det Gram_R(1,u,v,uv) = (βδ)^4 (1−ρ²)^2
                     = ((1−a²)(1−b²) − (ab−Re(uv))²)^2.
```
Write the axes as i and ρ i+sqrt(1−ρ²) j, choosing an orthonormal imaginary frame. Modulo earlier columns, the four coordinates of 1,u,v,uv have successive factors 1,β,δsqrt(1−ρ²),βδsqrt(1−ρ²). Squaring their product gives the determinant. Thus separate powers of u and v have identical real-part sequences for every possible ρ, but joint rank can be two or four. The simple example (i,i) versus (i,j) has two zero scalar traces in either model, while Re(uv) is −1 versus 0. One mixed scalar determines the toy rank and volume. Re(vu)=Re(uv), so this scalar does not distinguish order; uv−vu is the missing oriented imaginary component.

This is a controlled obstruction to replacing a mixed comparison by separately collected traces. It is *not* a fourth-rank estimate for the manuscript's arithmetic space, a claim that its local phases can be selected at will, or an assertion that this specific mixed scalar is used by its proof. It belongs with the atlas's marked Frobenius and mixed-observation cards, and the tournament practice of retaining a named seam rather than only scalar counts.

## Bridge 2: the jet-support recognition cutoff is sharp

Chapter 1 recognizes a point from a nonzero functional supported on its first k Taylor coefficients, for a degree-b line bundle L with b>2k. Here is the exact boundary test over an algebraically closed field. Let J_P and J_Q be the images in H⁰(E,L)∨ of the dual restrictions to kP,kQ, for distinct points and k≥1. At b=2k both individual restrictions are surjective, and
```
dim(J_P ∩ J_Q) =
  1 if L is isomorphic to O(kP+kQ),
  0 otherwise.
```
The joint rank is h⁰(L)−h⁰(L(−kP−kQ)); each image has dimension k; a degree-zero line bundle on an elliptic curve has one section exactly when it is trivial. In the collision case the shared functional cannot drop the highest jet at either point: with one multiplicity changed to k−1 the sum of multiplicities is 2k−1, the kernel line bundle has positive degree one, and the combined restriction is surjective. For k=1 and L=O(2O), the familiar pair P and −P gives the coincidence whenever P is not a 2-torsion point. This is the same type of marked-gluing test as the repo’s paired tournament restrictions: individually surjective projections need not separate two marked supports. It is specifically about recognizability *after* a functional with jet support exists. It does not produce the arithmetic functional, descend it to Q, or replace the slope argument.

## Next check

Compare the manuscript's mixed-degree polarization and same-family rank estimate with the atlas's same-carrier requirements, then follow the proof of point extraction from the bounded-height contradiction. For either step, record the first hypothesis that is not visible in the tournament trace table alone. The two local tests above already separate scalar recurrence, mixed rank, and point recognition.
