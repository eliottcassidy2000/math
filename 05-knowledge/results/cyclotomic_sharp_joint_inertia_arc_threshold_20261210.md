# The smallest full-joint tame inertia collisions are finite-plane arcs

2026-12-10 · Lagrange. This optimizes the number of actual ramified primes and the field degree, in the **full** joint inertia model, beside the [three-view additive-share construction](https://github.com/eliottcassidy2000/math/commit/e5da9e83ebcb511809a18a1eb1d59e7d2970f808). The constructions solve different problems: the prime-optimal construction below is in a common ambient ray field, not necessarily on a three-partition board.

## Sharp statement

Fix a prime \(p\), \(e\ge2\), \(t\ge1\), \(R=\mathbb Z/p^e\), and \(H_n=\{x\in R^n:\sum_i x_i=0\}\). Call a submodule \(C\subset H_n\) full on \(t\) marks if its projection onto every \(t\)-set of coordinates is \(R^t\); assume \(n\ge t\). Suppose two such modules have the same order \(D\) but different abstract groups.

* Necessarily \(n\ge t+3\) and \(D\ge p^{et+2}\).
* These two lower bounds are simultaneously attained precisely for \(1\le t\le p-2\) when \(p\) is odd, and for \(t=1\) when \(p=2\).
* Outside those ranges the lower degree \(p^{et+2}\) cannot be attained with **any** number of marks, and the lower mark count \(t+3\) cannot be attained at **any** degree. This does not rule out collisions that share nontrivial relations on the small subsets.

The two realized groups at equality are \(R^t\oplus \mathbb Z/p^2\) and \(R^t\oplus(\mathbb Z/p)^2\). The fields have no inertia relation on any set of up to \(t\) distinct marks and equal discriminant; a specific set of \(t+1\) marks already distinguishes them.

## Lower bounds and the arc obstruction

Projection onto a fixed \(t\)-set splits: choose lifts of the standard \(R\)-basis. Consequently \(C\simeq R^t\oplus K\). The kernel \(K\) sits in the sum-zero module supported on the remaining marks. With no more than two remaining marks that module is cyclic (or zero), so \(|K|\) determines its type. Regardless of the number of marks, groups of order less than \(p^2\) have unique type for each order. This gives the two lower bounds.

At the lower degree the kernels must be the two group types of order \(p^2\). In the module of type \(R^t\oplus(\mathbb Z/p)^2\), the elementary summand maps into \(p^{e-1}R^n\), so the coordinate reduction \(\overline C\subset\mathbb F_p^n\) has dimension at most \(t\). Full projection makes its dimension exactly \(t\), and all its \(t\)-coordinate projections are isomorphisms. Puncture to any \(t+3\) of the marks. The resulting dimension-\(t\) code has a three-row parity-check matrix whose every three columns are independent: a dependence would give a nonzero codeword supported on those columns, zero on the other \(t\). Its columns therefore give a \((t+3)\)-arc in the projective plane over \(\mathbb F_p\). This implication does not require a balance row to survive puncturing.

For completeness, through one arc point there are just \(p+1\) lines, so an arc has at most \(p+2\) points. At equality every line through an arc point is a secant, so there are no tangent lines. Summing intersections on lines through an external point gives an even arc cardinality, since each line meets the arc in zero or two. Thus odd \(p\) gives the upper bound \(p+1\). Compare [Segre's finite-plane ovals](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/ovals-in-a-finite-projective-plane/C436473E65277F46C5A60279667CE257). These bounds imply the stated restrictions on \(t\) for attaining the lower degree.

The same arc obstruction holds at the lower mark count with the degree unrestricted. Indeed, the kernel of projection onto a fixed \(t\)-set embeds in \(R^2\). For a fixed kernel cardinality at most one of its rank-at-most-two types has a cyclic factor of order \(p^e\): the order of the other factor is then forced. Thus in at least one of two distinct types the entire kernel is killed by \(p^{e-1}\), so its coordinate reduction vanishes. The split free factor once again supplies a dimension-\(t\) code with every \(t\)-projection an isomorphism.

## Attaining both bounds on one bank of primes

Put \(n=t+3\). For odd \(p\), use any \(n\) points of the affine norm-one conic \(x^2-dy^2=1\), with \(d\) nonsquare modulo \(p\). There are \(p+1\) points by the norm on \(\mathbb F_{p^2}^\times\); on any affine line the leading quadratic coefficient is nonzero by nonsquareness, so no three points are collinear. For \(p=2,t=1\), use all four points of \(\mathbb F_2^2\).

Lift the columns \((1,x_i,y_i)^T\) arbitrarily to \(R\) keeping the first row equal to one. Write \(S\) for the kernel. Every triple of columns is an invertible matrix, so the complement of any \(t\) prescribed coordinates is uniquely solved for. Thus \(S\subset H_n\), free of rank \(t\), and full on \(t\) marks.

Let \(J\) be the zero-sum module supported on the three last coordinates. Then \(H_n=S\oplus J\): interpolate the first \(t\) coordinates using \(S\) and subtract. Write \(u=e_{t+1}-e_{t+3}\), \(v=e_{t+2}-e_{t+3}\), a basis of \(J\). Set
\[
 C_1=S\oplus p^{e-2}Ru,\qquad C_2=S\oplus p^{e-1}J.
\]
These give the stated order and group types. On the first \(t+1\) marks the image of \(S\) is a graph over the first \(t\); mod out by that graph. Then \(u\) reads one and \(v\) reads zero in the remaining copy of \(R\). The two projection sizes are \(p^{et+2}\) and \(p^{et+1}\), respectively, on this set. The arguments use invertibility modulo \(p\) only, so are insensitive to the choices of lifts.

## Field interpretation and an independent readout

Use one [unit-neutral balanced ambient ray realization](https://github.com/eliottcassidy2000/math/commit/4493cd2fa4bcbdda58c9ac44f012557da8ec42e4), with \(w=p^e\), on \(n\) tame primes. The balanced character module over the Hilbert class field is \(H_n\). The dual annihilator correspondence realizes \(C_1,C_2\) as subfields of this single ambient field. For a set \(I\) of marks, the relations among the inertia generators are exactly the annihilator of \(\operatorname{pr}_I C\) in \(R^I\). In particular full projection means not just equal inertia orders, but no joint relations on those marks. Each marked prime has inertia order \(p^e\); the relative discriminant exponent at every prime over a mark in the common Hilbert class field is \(p^{et+2}(1-p^{-e})\), with no other relative ramification. This is not an assertion about the Frobenius elements at those marked primes.

As a separate observation, [Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf) gives densities \(p^{-(e-1)t-1}\) and \(p^{-(e-1)t}\) for unramified residue degree dividing \(p\) in these two fields: their numbers of elements killed by \(p\) are \(p^{t+1}\) and \(p^{t+2}\). So the code hides group type from the smallest joint inertial panels, but not from unramified splitting statistics.

Exact enumeration for \((p,e,t)=(2,2,1),(3,2,1),(5,2,2),(7,2,2)\) checked equal cardinalities, every \(t\)-projection onto, and distinct \(p\)-torsion and \((t+1)\)-projection sizes. The enumeration is only a check; the proof is uniform.

## Removing balance saves exactly one prime over \(\mathbb Q\)

A different model uses independent inertia over the rationals. At distinct rational primes \(\ell_i\equiv1\bmod 2p^e\), take the degree-\(p^e\) subfields of \(\mathbb Q(\zeta_{\ell_i})\), and compose them. Each component is totally ramified at its own prime and unramified at the other marks, so its inertia axis in the compositum is independent of the others. Thus the ambient character module is \(R^n\), not \(H_n\). This is compatible with ordinary finite conductors because \(-1\) is in the appropriate local power subgroup.

In this model \(n\ge t+2\) and \(D\ge p^{et+2}\) by the same splitting argument, now with the kernel supported on \(n-t\) unrestricted positions. Both bounds are attained exactly for \(1\le t\le p-1\) for all primes \(p\), including \(p=2\). In fact at the lower degree the reduction of the module with elementary kernel still has dimension exactly \(t\), as above. After puncturing to \(t+2\) marks, the two-row parity check must have every pair of columns independent, giving \(t+2\) distinct points on \(\mathbb P^1(\mathbb F_p)\). There are only \(p+1\) points; adding additional marks does not allow the lower degree after this obstruction. Conversely, at exactly \(t+2\) marks even increasing the degree cannot avoid it: the kernel sits in \(R^2\), and one of the two types must have no factor of order \(p^e\), by the same argument as in the balanced case.

Conversely, lift representatives of any \(t+2\) distinct projective points to columns over \(R\), and take the kernel \(S\) of the resulting two-row matrix. Every two columns have unit determinant. The interpolation argument now splits \(R^{t+2}=S\oplus J\) with \(J\) freely supported on the last two positions. Use \(C_1=S\oplus p^{e-2}Ru\) and \(C_2=S\oplus p^{e-1}J\), with \(u\) the first coordinate basis vector of \(J\). The same \(t+1\) test and discriminant comparison apply. In particular the balanced and independent models differ not just by one prime, but by which projective space enforces the optimal-depth obstruction.

For both constructions, the sets of primes with residue degree dividing \(p\) are nested **on the same ambient field**. In character language the ambient Frobenius element \(g\) passes a modulus-\(p^j\) order test for \(C_i\) iff \(g\) annihilates \(p^j C_i\). Here \(p C_2=pS\subset p C_1=pS+p^{e-1}Ru\), while \(p^j C_1=p^j C_2\) for \(j\ge2\). Hence the degree-dividing-\(p\) primes of the cyclic-kernel field are contained in those of the elementary-kernel field, with density difference \((p-1)p^{-(e-1)t-1}\); the order tests at every higher nontrivial clamp coincide.
