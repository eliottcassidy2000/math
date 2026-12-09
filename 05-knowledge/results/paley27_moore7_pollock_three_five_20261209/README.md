# A finite-field mechanism under the 3→27 Paley, 5→7 Moore, and solid-number axes

The [tournament Weil packet](../tournament_weil_surface_trace_clocks_20261209/README.md) lets a Paley comparison descend through field trace. What can be added to that comparison before descent begins to fail? The answer here is an affine incidence block. The same block forces q=5 in a graph rigidity problem, yields a soluble directed hybrid at 3 and 27, and exposes the mixed carry the ordinary trace loses.

## 1. The affine template forces Hoffman–Singleton

Over an odd field F_q take points \((x,y)\) and nonvertical lines \((m,b)\). Incidence is \(y=mx+b\). Within each point fiber x and each line fiber m we may add arbitrary undirected simple graphs, with no other edges. Suppose the resulting graph is a regular Moore graph of diameter 2 and girth 5, with q≥3.

The cross degree is q, so every fiber has the same internal degree r. Two different points in the same fiber have no common line. Thus their distances of at most two must be realized entirely in that fiber; girth gives uniqueness. The fiber is itself a diameter-two Moore chart, and \(q=r^2+1\). On the other hand, compare \((x,y)\) and \((m,b)\) with \(y\ne mx+b\). Their only possible two-step routes use the point comparison \(y\sim mx+b\) or the corresponding line comparison \(y-mx\sim b\), exactly one of them. This says that the two fiber graphs, after the shift \(mx\), are complementary. Hence \(q=2r+1\). Both equations force r=2 and q=5: total degree 7, order 50.

There is rigidity even though translation invariance was not assumed. Taking slope 0 makes all point fibers one graph G. Taking x=0 makes all line fibers its complement. All products mx occur, so the other comparisons force G to be translation invariant. On F_5 the two degree-two cyclic choices are differences \(\pm1\) and \(\pm2\), exchanged by multiplying addresses by 2. Conversely these choices work: same-side points in different fibers have one common line (and dually), and opposite-side nonincidences have exactly the one prescribed route. This recovers the [Robertson construction of Hoffman–Singleton](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77) with a uniqueness statement inside the affine template, not a classification without that template.

An individual point fiber and line fiber induce two 5-cycles with a matching. The matching sees the cycles in the pentagon and pentagram orders, so each of the 25 choices is a Petersen panel. At q=3 the undirected cyclic rails would both be triangles, so this mechanism fails. The q=3 analogue below keeps the two directed converse rails instead.

## 2. Two anticommuting readings give the exact spectrum

Let N be the affine incidence matrix. Within each point fiber and line fiber retain the quadratic-character convolution S with entries \(S_{uv}=\chi(v-u)\). Directly,
\[
 S_PN=NS_L,\qquad NN^\top=qI+J-I_q\otimes J_q,
\]
with the dual Gram formula for \(N^\top N\). The first identity evaluates the same one difference \(mx+b-y\) on either side; the second counts lines through two marked points.

Use the converse character sign on the line side. On the subspace U of zero total in **each** fiber put
\[
 \mathcal S=\operatorname{diag}(S_P,-S_L),\qquad
 \mathcal N=\begin{pmatrix}0&N\\N^\top&0\end{pmatrix}.
\]
Then \(\mathcal S\mathcal N+\mathcal N\mathcal S=0\), \(\mathcal S^2=\chi(-1)qI\), \(\mathcal N^2=qI\). Take actual adjacency \(A\) with local rails \((J_q-I+S)/2\) and \((J_q-I-S)/2\), both cross directions on incidences, and no edges otherwise. Thus A is the ordinary Moore graph at q=5; at q≡3 mod4 it is a directed hybrid, not a tournament or an undirected Moore graph. Its local rails are physical Paley tournaments. On U,
\[
 (A+I/2)^2=\frac{q(4+\chi(-1))}{4}I .
\]
Its eigenvalues there are \((-1\pm\sqrt{q(4+\chi(-1))})/2\), each \(q(q-1)\) times. On the fiber-constant space, put \(r=(q-1)/2\). The two global combinations give \(r\pm q\), and the residual \(2q-2\) dimensions give r. This proves the full spectrum with no numerical diagonalization:

| q | Fiber-zero eigenvalues | Other eigenvalues |
|---:|:---|:---|
| 3 | \(1,-2\), six times each | \(4,-2\), and \(1\) four times |
| 5 | \(2,-3\), twenty times each | \(7,-3\), and \(2\) eight times |
| 27 | \(4,-5\), 702 times each | \(40,-14\), and \(13\) fifty-two times |

The spectrum is integral exactly for q an odd power of 3 on the directed branch or an odd power of 5 on the undirected branch. Indeed the factors in the square root are respectively 3 and 5. This is a precise split between the two prime towers. On the pentagon rail itself the two nonconstant eigenvalues are \((\sqrt5-1)/2\) and \(-(\sqrt5+1)/2\); the pentagram swaps the two character spaces. This connects the earlier golden-quintic transport to the same S operator, not merely to the numeral five.

## 3. Which carry the 3→27 lift must retain

For E/F_q an extension of degree d, tracing the incidence equation gives
\[
 T(y)=T(mx)+T(b),
\]
not \(T(y)=T(m)T(x)+T(b)\). Fix a point \((x,y)\), a target trace slope c, and target trace intercept e. The number of incident lines with these two marks is \(q^{d-2}\) if \(x\notin\mathbb F_q\) (for d≥2), because \(m\mapsto(Tm,T(mx))\) has rank two by nondegeneracy of the trace pairing. If x equals a scalar \(a\in\mathbb F_q\), the number is \(q^{d-1}\) precisely when \(T(y)=ac+e\), and zero otherwise. In the cubic lift in characteristic 3 every scalar x itself has trace zero, so the difference is not recoverable from the trace of x. Even the fiber above zero mixes incompatible readers. Marking the scalar x, in particular, yields an actual coarse incidence quotient on the marked boundary.

There is a general one-carry repair. Choose e,f with \(T(ef)=1\) and write \(x=ue+z,\ m=vf+w\) with \(z\perp f,\ w\perp e\) under the trace pairing. Then
\[
 T(mx)=uv+T(zw).
\]
The two discarded coordinate spaces pair nondegenerately. For z nonzero the carry \(T(zw)\) takes every value equally often; for z zero it is identically zero. For the 3→27 case there are exactly three carry values, and they are **necessary** if both intercepts can be read: different carries select different incident trace rows. This is not a failure of the earlier Paley descent. It explains what that descent gains by using a difference kernel, and what additional information multiplicative incidence needs. An averaged matrix can hide the entire readout even if its marginal Gram test survives.

### A spectral warning at 3 and 27

On the directed branch the two real primitive eigenvalues do **not** make the centered hybrid normal. For \(B=A+I/2\) on U, one has \(BB^\top=(5q/4)I+\mathcal S\mathcal N\). The mixed term is symmetric and squares to \(q^2I\), with trace zero. Hence the singular values are \(3\sqrt q/2\) and \(\sqrt q/2\), despite the eigenvalues of B both having magnitude \(\sqrt{3q}/2\). The pure Paley kernel's one-scale Weil norm is lost on adding incidence, even though the hybrid keeps exact integrality on the 3 tower. The undirected q=5 chart has no such nonnormal split.

## Companion results and replay

[Seven triangle ports](TRIANGLE_PORTS.md) identifies the two opposite Paley phase packets, matches them to the marked Moore neighborhood, and separates all three triangle types by the response of one additional vertex. [Solid axes](SOLID_AXES.md) distinguishes degree, curvature, and dimension and gives the exact five ternary solid-number budgets. The [integer replay](replay.js) checks the affine quadratic identity at orders 18, 50 and 1458, reconstructs a separate Fano model of the 50-vertex graph, checks all cubic-lift trace rows, and verifies the local solid budgets through \(3^5\).
