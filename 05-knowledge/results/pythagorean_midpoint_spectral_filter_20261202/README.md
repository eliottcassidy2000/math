# The Pythagorean midpoint filter: sphere, flat, and hyperboloid

2026-12-02. Exact algebraic bridge and a prime-hypotenuse tournament mask. This extends the [tournament spectral filter](../tournament_tensor_holonomy_20261202/README.md) and the repository's [Gaussian–Farey light-cone pairing](../../../01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) and [primitive norm fibres](../endpoint_pythagorean_fibers_20261019.md). Geometric closure is not a claim about the existence or prices of curved spectral spaces. [The spectral price theorem](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf) used here is Euclidean.

## One pair of integer slopes, three geometries

Write u=(m,n), v=(r,s), and
\[
P_u=(m^2-n^2,2mn,m^2+n^2),\quad C_u=m^2+n^2,\quad D=ms-nr.
\]
Coprime parameters of opposite parity give primitive Pythagorean triples, with signs and degenerate coordinate rays allowed when discussing the whole cone. Put Q(X,Y,T)=T²−X²−Y². The inherited Gaussian–Farey identity (by expanding two squares) gives
\[
Q\left(\frac{P_u+P_v}{2}\right)=D^2,\qquad
1-\left\|\frac{(P_u)_{XY}/C_u+(P_v)_{XY}/C_v}{2}\right\|^2
=\frac{D^2}{C_uC_v}.
\]
The second equality is the squared Euclidean chord midpoint deficit on the unit sphere, or on its equatorial circle. Thus the exact same determinant measures two things: a midpoint falling inside the spherical shell in its ambient Euclidean chart, and a midpoint entering the timelike cone off the Pythagorean null shell. For D≠0, the unnormalized midpoint divided by |D| is on the future unit hyperboloid, the usual model of hyperbolic space. When |D|=1 no division is needed. For example the primitive (3,4,5) and (5,12,13), from (2,1) and (3,2), average to (4,8,9): 9²−4²−8²=1. A Farey edge is thus an exact unit hyperboloid point in this gauge.

There is also a purely flat interpretation: for equal-radius Euclidean endpoints x,y, the midpoint m satisfies ||x||²=||m||²+||x−m||². This is the Pythagorean identity on the center–midpoint–endpoint triangle. It is the reason the Euclidean Behrend shell cannot contain a nonconstant arithmetic midpoint. Intrinsically, two points on a radius-R circle about O and their geodesic midpoint form the same perpendicular-bisector right triangle in each constant-curvature model. If h is half the chord's geodesic length and r is the midpoint's radius, the [constant-curvature cosine laws](https://www.maths.dur.ac.uk/users/anna.felikson/Geometry/Geometry24/notes.pdf) give
\[
R^2=r^2+h^2,\quad
\cos R=\cos r\cos h,\quad
\cosh R=\cosh r\cosh h
\]
in curvature 0, +1, −1 respectively. In the spherical statement take R<π/2 to stay in a hemisphere. A great-circle equator instead has nontrivial intrinsic midpoints on the shell. Don't transplant positivity to an arbitrary indefinite shell either: X²+Y²−T²=1 contains the entire line (1,t,t), which has arithmetic progressions. The future cone or timelike sheet is doing real work.

## The converse at unit defect

Every integral (X,Y,T) with T>0, Q=1 and Y even is the midpoint of a unique unordered pair of signed primitive Pythagorean rays of the displayed Euclid form, with |D|=1. Here signed refers to the first two coordinates; the primitive vector on a ray has positive T, and parameters are taken modulo simultaneous sign.

Indeed
\[
M=\begin{pmatrix}T+X&Y\\Y&T-X\end{pmatrix}
\]
is positive definite integral of determinant one. Choose a shortest nonzero integer vector for the form (it is primitive), and extend it to a unimodular basis. Shear the second vector to get matrix entries a,b,c with c≥a and |b|≤a/2. Then 1=ac−b²≥3a²/4 forces a=1, b=0, c=1. Reversing the basis change writes M=UUᵀ for integral unimodular U, unique up to signed permutation of columns since those are the integral orthogonal matrices. With Y even and determinant one both diagonal entries are odd, so M≡I mod 2. Modulo 2 the rows of U therefore have norm one and are distinct coordinate vectors. Each column has opposite parity and is primitive. Reading the two columns as slope parameters gives the promised midpoint. This is a statement about an integral parity sector; it does not say every signed pair has positive legs or that all parity sectors are represented. Replay exhausts the 117 such points with T≤120.

## Two actual synchronization masks

**Vector mask.** The positive-time *primitive* integral points on Q=0 form an average-free set of vectors, for averages of any fixed length. For positive-time null vectors the spatial triangle inequality is strict unless all lie on the same ray. If their arithmetic average is again null all must be on that ray, and primitiveness forces all equal. Consequently one can put these vectors, not merely an arbitrary Behrend code, in the difference slots of the tournament cycle filter. Primitive matters: nonprimitive vectors on one ray give trivial counterexamples to the intended uniqueness. This direct vector version makes no near-quadratic density claim.

**Scalar mask with no exponent loss.** For any fixed polygon length k≥3, the one-dimensional spectral mask can be made entirely of prime primitive hypotenuses, still with q^(2−o(1)) accepted shared labels using q slots per wire. Start with the preceding Behrend average-free set S⊂[1,N], of size N^(1−o(1)), for averages of k−1 terms. Average over integer shifts a∈[0,2N]. For each s∈S every prime p≡1 mod 4 in (N,2N] occurs at a=p−s, always an allowed shift. Hence some a retains ≫|S|/log N prime values by the [prime number theorem in progression 1 mod 4](https://pub.math.leidenuniv.nl/~evertsejh/ant20-1.pdf). Each is a primitive hypotenuse by the sum-of-two-squares theorem and Euclid's formula. Translation and taking a subset preserve average-freeness. The retained d's are at most 3N. Use q=6(k−1)N slots, giving at least q/2 starting values for each d and thus q^(2−o(1)) labels. This also gives the result for general sufficiently large q by taking the corresponding floor for N. The construction preserves the spectral *rate* of the planar mask; it does not impose curved spectral axioms.

As a small exact example, with q=512 the permitted differences {29,37,101} are progression-free primes ≡1 mod4. They give primitive triangles (20,21,29), (12,35,37), (20,99,101) and exactly (512−58)+(512−74)+(512−202)=1,202 marked clockwise labels. Like the earlier mask, this counts specified-direction transversal cycles, not all directed triangles or all Hamiltonian paths.

Replay: node replay.js verifies the integral midpoint classification in the stated range and constructs/checks the finite prime mask.
