# The hidden fourth direction at infinity

The useful bridge is a common marked object, not an identification of all the operations. It extends the [sphere and Collatz transfer study](../collatz_rational_approximants_riemann_sphere_20261013.md), the [arithmetic seam notes](../arithmetic_seams_20260921_operations.md), the [fruit tetrahedron](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), [Gaussian primitive composition](../../../01-canon/theorems/THM-3336-primitive-gaussian-multiplication-content-curved-farey-triangulation.md), and the [signed Chebyshev returns](../tournament_rational_cycle_bijections_20261207/README.md). The early [two-sheet reflection](../../../07-reflections/the-two-sheeted-cover.md) is useful inspiration; here the two-sheet map is explicit and does not assert a branched-cover topology for the discrete set of all tournaments. For standard background see the [point blowup and its exceptional projective line](https://stacks.math.columbia.edu/tag/0AAQ) and [cross-ratio permutations](https://people.maths.ox.ac.uk/hitchin/files/LectureNotes/Projective_geometry/Chapter_4_The_Klein_programme.pdf). Replay: `python replay.py`.

## 1. Five indeterminate forms, four actual corners, six point centers

Over \(\mathbb C\), write \(x=[X:U]\), \(y=[Y:V]\). The four maps are
\[
x\pm y=[XV\pm UY:UV],\qquad xy=[XY:UV],\qquad x/y=[XV:UY].
\]
A pair of homogeneous coordinates \([0:0]\) is not a sphere point. These maps have the following **joint** footprint:

| Corner on \(\mathbb P^1\times\mathbb P^1\) | Undefined operators |
|---|---|
| \((0,0)\) | quotient |
| \((0,\infty)\) | product |
| \((\infty,0)\) | product |
| \((\infty,\infty)\) | sum, difference, quotient |

The five expressions in the question are therefore not five independent singularities. The two addition signs share the same input corner; product's \(0\times\infty\) has two ordered versions. On the complex sphere \(\infty\) has no approach sign; using \(x=T,\ y=-T+c\) shows that \(\infty+\infty\) can tend to any \(c\), while \(x=T,\ y=T-c\) does the same for subtraction. Positive real signed infinity is a different compactification. The old rational sphere transfer distinguishes a one-variable function having a pole (a definite value \(\infty\)) from a two-variable map having a genuine basepoint (no value without an approach); this is precisely the difference here.

An ordinary blowup at each corner resolves product and quotient: the local form \([a:b]\) or its reciprocal becomes a direction on the exceptional line. Addition and subtraction need one more step each. Use \(a=1/x,\ b=1/y,\ t=b/a\) near the last corner. Then
\[
x/y=t,\qquad x+y=\frac{t+1}{at},\qquad x-y=\frac{t-1}{at}.
\]
On the first exceptional line, the sum misses its value at \(t=-1\) and the difference at \(t=+1\). All other points on that line give \(\infty\) for the respective operator. Near the exceptional point \(t_0=\pm1\), set \(t=t_0+ka\). The corresponding operation becomes \(k/t\) and hence tends to \(k/t_0\). The complementary blowup chart gives \(\infty\) when \(k=\infty\). This is an exact second-scale address, not a rule assigning arbitrary values.

Consequently the minimal simultaneous resolution **by ordinary point blowups** has four proper centers and two infinitely near centers. Any such resolution has to address each of the four proper basepoints; after the first blowup over \((\infty,\infty)\) its two distinct remaining basepoints must likewise be addressed. The calculation above proves sufficiency. This is in characteristic different from two; in characteristic two the two cancellation directions coincide. The joint exceptional image in the \(x+y,x-y\) output pair has at least one infinity: if both outputs stayed finite then so would \(x=(A+B)/2,\ y=(A-B)/2\). Conversely every point of those two boundary lines is approached. Thus the two exceptional values cannot be assigned independently at that corner.

## 2. The central line carries a harmonic tetrahedron

The exceptional line over \((\infty,\infty)\) has the four marked directions
\[
 0,\infty\quad\text{(the original two axes)},\qquad -1,+1\quad\text{(the two cancellations)}.
\]
The first two come from the strict transforms of the two boundaries through the corner. The other two are where the extra blowups attach. This is a harmonic quadruple **on one physical exceptional line**. For arbitrary four marked points there is a cross-ratio: fix three to \(\infty,0,1\); the fourth is the coordinate that remains. The limits \(t=0,1,\infty\) distinguish the three 2+2 splits of the marks, also the three perfect matchings of \(K_4\) by opposite edges. Relabeling factors through \(S_4/V_4\) on those splits. Forgetting the fourth mark leaves a projectively rigid triple with no cross-ratio. This is the precise sense of the hidden fourth point, not a claim that the zeros and poles themselves are vertices of a Euclidean tetrahedron.

For the notation \(\{f,+,-,g\}\), take the precise **two-channel reading** \((f,g)\mapsto(f+g,f-g)\). The September operation notes explicitly leave the original \(f,g\) undefined, so this is a chosen model rather than an attribution of a fixed older meaning. Its action on the slope \(t=g/f\) is
\[
L(t)=\frac{1-t}{1+t},\qquad
L:\ (0\ \ 1)(\infty\ \ {-1}).
\]
It exchanges the two axes with the two cancellations. The other double transposition \(J(t)=-1/t\) changes the antipodal sign; together they act transitively on the four marked ports. This is an action on the projective directions. It does **not** act as local automorphisms on the six-center resolved model: the axes were not blown up at that stage. The smallest further point refinement of the first exceptional neighborhood that is invariant under \(\langle L,J\rangle\) blows up the other two ports too, since the set of centers must be invariant under the transitive induced action. The transformations act there by the functorial lift of their linear representatives on the two-dimensional local chart. This is a local equivariant statement, not a global symmetry of all sphere operations.

### An exact tournament test for the harmonic four

Over \(\mathbb F_p,\ p\equiv3\bmod4\), orient an edge \(v_i\to v_j\) when the determinant of their chosen homogeneous columns is a nonzero square. Changing the sign class of a column is a cut switch. For \(\infty,0,1,-1\) take columns \((1,0),(0,1),(1,1),(-1,1)\). The infinity vertex is a source. In the remaining triangle \(1\to0\to-1\) is fixed; its closing arrow \(-1\to1\) is present exactly when \((2/p)=-1\). Thus this fixed port presentation has three Hamiltonian paths for \(p\equiv3\bmod8\), one for \(p\equiv7\bmod8\). For comparison, this is the same two-residue gate as the [rational 29/16 relative Paley test](../tournament_rational_cycle_bijections_20261207/README.md), now from the determinant of the harmonic fourth edge.

There is also a signed-lift check. In the quotient of \(\operatorname{GL}_2(\mathbb F_p)\) by square scalars take
\[
  J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
  L=\begin{pmatrix}-1&1\\1&1\end{pmatrix}.
\]
They obey \(J^2=-I,\ L^2=2I,\ JL=-LJ\), and their projective images give the Klein four action on the ports. When \(p\equiv3\bmod8\), all three nonidentity lifts square to the nontrivial central class, giving \(Q_8\). When \(p\equiv7\bmod8\), only the lift of \(J\) squares to that class and the group is dihedral of order eight. In this latter case \(L\) has nonsquare determinant and acts by relabeling followed by a cut-switched converse. These are signed projective lifts, not automorphisms of the displayed tournament.

## 3. The fruit fourth conductance is literally the second exceptional address

The older fruit circuit closes when
\[
  x^{-1}+y^{-1}+z^{-1}+w^{-1}=0,\quad x+y+z+2(N+3)w=0.
\]
Here \(w\) is the hidden signed return conductance, and \(N\) the fruit score; \(x,y,z\) are pair sums in that model. Keep \(z,w\) finite and nonzero and approach \(x,y\to0\). Put \(A=-1/z-1/w\). The first equation gives exactly
\[
 y=\frac{x}{Ax-1},\qquad \frac{y/x+1}{x}\longrightarrow-A.
\]
Thus the irreducible approach is the sum-cancellation direction \(-1\); the remaining conductances prescribe the *second* exceptional coordinate. For the score-four plane with \(z=1\), \(w\to-1/14\) and \(A\to13\). The resulting branch begins \(y=-x-13x^2-169x^3+O(x^4)\). This is a boundary computation in the signed projective model, not a path that stays in the original positive-fruit region. It is the same hidden-data mechanism as a marked return, with an explicit formula identifying what is lost.

## 4. Exact addition, multiplication, and an exponentiation ceiling

The Pythagorean parameter \(t\) gives
\[
(c(t),s(t))=\left(\frac{1-t^2}{1+t^2},\frac{2t}{1+t^2}\right),\qquad
W(t)=c(t)+is(t)=\frac{1+it}{1-it}.
\]
The same \(L(t)\) swaps \(c,s\); e.g. \(1/2\mapsto1/3\) swaps \(3/5,4/5\). And
\[
t\oplus u=\frac{t+u}{1-tu},\qquad W(t\oplus u)=W(t)\,W(u).
\]
So addition of angles, multiplication of unit complex numbers and iteration by integer powers are literally transported by one coordinate. The homogeneous rule for \(\oplus\) has no basepoint over the reals (if \(t+u=0\) and \(tu=1\) then \(t^2=-1\)). Over \(\mathbb C\) its two basepoints \((i,-i),(-i,i)\) are carried by \(W\) to the same old \((0,\infty),(\infty,0)\) product corners. In the Chebyshev chart, \(x=W+W^{-1}\), the omitted partner \(y=W-W^{-1}\) satisfies \(x^2-y^2=4\) and squaring sends \((x,y)\) to \((x^2-2,xy)\). This is the hidden sign in the recent 63/65 return calculation.

The hypotenuse analogy has an exact obstruction too. Integer exponent \(m\) is repeated composition, and \(z\mapsto z^m\) extends as a sphere map. **Variable exponentiation is not a rational two-variable operation on the same sphere product:** a rational map given by fixed bidegrees puts a uniform bound on the degrees of its nonexceptional one-variable slices, while the slices \(z^m\) have unbounded degree. Ordinary point blowups cannot repair a map that is not rational to begin with. Analytically \(e^{w\log z}\) needs the logarithm sheet as another mark; changing it multiplies the answer by \(e^{2\pi iw}\). This is different from forgetting a first-order direction at a rational basepoint.

### The four sign readings isolate a product, and sixth powers finally cost more

For a polynomial \(P\) take the four evaluations at \(\pm f\pm g\) and retain their signed mixed difference
\[
C_P(f,g)=\tfrac14(P(f+g)-P(f-g)-P(-f+g)+P(-f-g)).
\]
This is a Walsh coefficient, in the same precise sense as the four signed attachment probes, not a Hamiltonian path count. If the even part of \(P\) has top degree \(2m\ge2\), the separation rank of \(C_P\) as a sum of products of a polynomial in \(f\) and a polynomial in \(g\) is **exactly \(m\)**. The monomial matrix uses only \(f,f^3,\ldots,f^{2m-1}\) and the corresponding list for \(g\); its top antidiagonal has nonzero binomial coefficients, with zeros beyond it, so the matrix is invertible. If no positive even degree is present the contrast vanishes. Thus the quadratic case is the only rank-one mixed channel (up to constant and odd terms).

There is a stronger low-power exception **on a fixed norm shell**. With \(S=f^2+g^2,\ p=fg\), the contrasts for powers 2, 4 and 6 are
\[
2p,\quad4Sp,\quad6S^2p+8p^3.
\]
Indeed \(C_{z^{2m}}=((S+2p)^m-(S-2p)^m)/2\). The second and fourth powers read just the same product once the norm is fixed, but the sixth is the first to add a genuinely nonlinear harmonic. This qualifies the older “up to fourth powers” intuition: the equality is exact where the conserved norm is kept and fails at a specified next order, even before one asks about a discrete embedding.
