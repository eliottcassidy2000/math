# The realizable tame obstruction spaces are Plücker spans

For the [central lifting test on an elementary abelian marked quotient](https://github.com/eliottcassidy2000/math/commit/d926babf44b8499013fd6d988957e6ba0a914e7c), take an odd prime \(p\), \(k=\mathbf F_p\), and \(E=k^r\). The dual of the central extension parameter space is \(\bigwedge^2 E\oplus E\), with the two summands recording the commutator and power tests. A tame conductor row is \((w\wedge v,-cv)\), where \(v\ne0\) is the marked inertia, \(w\) the marked Frobenius, and \(c=(q-1)/p\bmod p\).

Adjoin a single formal axis \(e_0\), giving \(\widetilde E=E\oplus k e_0\), and identify
\[
  \bigwedge\nolimits^2E\oplus E\longrightarrow
          \bigwedge\nolimits^2\widetilde E,\qquad
                    (a,b)\longmapsto a+ e_0\wedge b.
\]
**The exact realizable row spaces are the linear spans of their decomposable bivectors.** Thus the projective arithmetic test directions are precisely the rational points of the Plücker Grassmannian \(\operatorname{Gr}(2,\widetilde E)\), not all points of its ambient projective space. In rank three this gives a complete quadratic-type test and a sharp bound on the size of an unrealizable space.

## 1. From tame rows to the Grassmannian and back

Under the identification a local row becomes \((w-ce_0)\wedge v\). Conversely any nonzero simple bivector is a wedge with one factor in \(E\), because its two-plane intersects the hyperplane \(E\) in at least a line. Choose a nonzero \(v\) in that intersection and scale its other factor to represent the given vector exactly. Reading off its \(E\) and \(e_0\) coordinates recovers \(w,c\). The earlier mixed-depth odd conductor realization gives arbitrary finite lists of such rows, choosing exact depth two for \(c=0\), and residue \(1+pc\bmod p^2\) for \(c\ne0\). Add depth-two rows with zero \(w\) if needed to make inertia span \(E\); these add no obstruction directions. Brauer injectivity gives the stated row space as the exact system of global arithmetic lifting equations. On the ordinary Habiro scalar affine the central obstructions still vanish.

Let \(L\) be a realizable space of dimension \(d\). Among its decomposable bases, choose for each basis vector an inertia vector in the corresponding two-plane intersected with \(E\). Let \(s(L)\) be the maximum inertia rank of such a choice (zero for the zero space). Then the **minimum total number of tame sites** for a surjective marked quotient having exact row space \(L\) is
\[
                               d+r-s(L).
\]
The basis and extra zero rows construct this many. Conversely any list of \(N\) sites contains a \(d\)-row basis with inertia rank at most \(s(L)\), and its remaining \(N-d\) sites can increase inertia rank by at most \(N-d\). This also accounts for decomposable directions whose inertia is constrained because their plane is not wholly in \(E\).

## 2. Exact classification for rank three

Now \(\widetilde E=k^4\). Fix a volume form to write
\[
                             Q(z)=\tfrac12 z\wedge z\in k .
\]
This is the split Klein quadratic form, of rank six and Witt index three. One sees the split form directly from the three pairs of complementary basis bivectors. Its nonzero zeros are precisely the decomposable vectors; equivalently, the Pfaffian of a four-dimensional alternating matrix vanishes exactly at rank at most two. For background see [the Klein-quadric formulation](https://www.sciencedirect.com/science/article/abs/pii/S0097316522000437).

Restrict \(Q\) to \(L\). Then:
* If the restriction has rank zero, rank at least three, or rank two of split type, \(L\) is realizable.
* If it has rank one or rank two of nonsplit type, the realizable span inside \(L\) is exactly the radical of \(Q|_L\), and \(L\) is not realizable.

For the second case, the nondegenerate quotient is anisotropic, so all zeros lie in the radical. For the first, ranks at least three over a finite field have a nonzero isotropic vector. For instance a diagonal ternary form has a zero with the third coordinate set to one, by intersecting two translates of the sets of multiples of squares, each of size \((p+1)/2\). An isotropic vector in a nondegenerate space gives a hyperbolic pair \(e,f\) with polar pairing one. A vector \(x\) orthogonal to that pair is a linear combination of zeros because \(x+e-Q(x)f\) is a zero. So the zeros span this quotient and also the original space, since the radical already consists of zeros.

Every \(L\) of dimension at least four is realizable. The radical has dimension at most \(6-\dim L\), so the only rank less than three that can occur there is rank two in dimension four. If the radical is the two-plane \(U\), then \(L=U^\perp\). Since the ambient six-dimensional space is split, \(U^\perp/U\) is split of dimension two (extend \(U\) to two hyperbolic pairs). Thus this case is also realizable.

The dimension-four assertion is sharp. For a basis \(e_0,e_1,e_2,e_3\), set
\[
 L=\langle e_0\wedge e_1,\ e_0\wedge e_2,\
                    e_0\wedge e_3+e_1\wedge e_2\rangle .
\]
The first two directions are radical, and the coefficient of the third contributes a nonzero multiple of its square to \(Q\). Thus no tame board has exactly this three-dimensional row space, though it has a realizable two-dimensional radical. Geometrically the last direction couples the power test on the third coordinate to a commutator in the first two, with no common inertia factor.

In particular the realizable one-dimensional row spaces number \({4\brack2}_p=(p^2+1)(p^2+p+1)\), out of \((p^6-1)/(p-1)\) possible lines. Thus a randomly chosen single linear obstruction direction in rank three is typically *not* a tame conductor row. These statements classify the tame arithmetic test space, not an actual scalar torsor kernel.
