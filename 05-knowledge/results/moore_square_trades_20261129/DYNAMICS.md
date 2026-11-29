# The same return sign behind the rational triangle, the quadratic six-cycle, and a legal square trade

## Two parameters, determined by one repeated separation

**PROVED.** Let a real map \(f(x)=x^2+c\) act elementwise on unordered pairs of distinct real numbers. Suppose three different pairs form an orbit of exact length three, each pair has rational sum and product, and two of their absolute separations agree. Then \(c=-29/16\) or \(c=-71/48\). In the first case the pairs are the three sides of the known rational 3-cycle. In the second case they are conjugate pairs of one exact period-six orbit in \(\mathbb Q(\sqrt{33})\). The assumptions concern the pair orbit and do not require the full rational six-cycle conjecture.

For a pair write \(S=x+y\), choose a temporarily ordered difference \(D=x-y\), and transport its order by \(f\). Then
\[
     D'=SD, \qquad 2S'=S^2+D^2+4c .
\]
Rotate the three separations to \(a,\rho a,a\), with \(a,\rho>0\). Consequently the successive sums are \(S_0=\epsilon_0\rho,S_1=\epsilon_1/\rho,S_2=\epsilon_2\) with \(\epsilon_i\in\{\pm1\}\). Since \(S_0\) is rational, \(\rho\) is rational. Subtract the equations beginning at indices 0 and 2, where the separations coincide. This gives
\[
        \rho^3+2\epsilon_0\rho^2-\rho-2\epsilon_1=0 .
\]
The positive rational roots can only be 1 or 2. For \(\rho=1\) all squared sums and squared separations are constant, forcing the sums themselves constant. This repeats the same unordered pair. Thus \(\rho=2\) and \(S_0=-2,S_1=-1/2\). Solving the remaining two equations gives \(a^2=(19+8\epsilon_2)/12\), \(c=(-5-a^2)/4\). The product of the three successive sums, \(\epsilon_2\), tells whether the first ordered pair returns in its original order.

* With \(\epsilon_2=1\) the first pair is \(\{-7/4,-1/4\}\). Its three images are the three sides of \(-7/4\to5/4\to-1/4\to-7/4\) at \(c=-29/16\). Traversing this triangle as a degree-two cycle permits every wedge to be closed cyclically on its three vertices.
* With \(\epsilon_2=-1\) the first pair is \(\{-1\pm\sqrt{33}/12\}\). Its third image reverses its two marked points. All six points have period six, since the three conjugate pairs are distinct and disjoint. The other pairs are \(\{-1/4\pm\sqrt{33}/6\}\) and \(\{-1/2\pm\sqrt{33}/12\}\). This is the six-cycle in §3 of Stoll's paper at \(c=-71/48\). These two parameter values differ by exactly \(1/3\). [Stoll, published paper](https://doi.org/10.1112/S1461157000000644) · [Prior triangle-gap classification and multiplier](../quadratic_cycle_synchronization_20261125/QUADRATIC-CYCLE-SYNCHRONIZATION.md)

**CITED, conditional in the rational case.** Stoll separates the genus-four curve of unmarked six-cycles, \(X_0^{\rm dyn}(6)\), from its marked cover \(X_1^{\rm dyn}(6)\). Five of ten known rational points on the quotient are cusps; the other five are Galois-stable cycle orbits. His Theorem 6 shows that rank three for the Jacobian gives precisely those ten points and only cusps upstairs over \(\mathbb Q\). Theorem 7 uses analytic continuation, the functional equation and the rank part of BSD for this Jacobian. The two explicit pair orbits above are unconditional. The earlier order-six linear lift at \(-29/16\) is another system, where dividing opposite vectors identifies a six-cycle with the three rational states. [Stoll](https://arxiv.org/abs/0803.2836) · [THM-4146, projective lift](../../../01-canon/theorems/THM-4146-rational-three-cycle-order-six-lift-horizontal-divisor-fibre-firewall.md)

## A binary return sign on an entire degree-57 board

**PROVED.** Label the 56 sheets at each of 57 branches by \((u,z)\in\mathbb Z/28\times\mathbb F_2\). On each branch pair choose a weight \(v_{ij}=-v_{ji}\bmod28\) and a bit \(b_{ij}=b_{ji}\). The reciprocal matching translates by \((v_{ij},b_{ij})\). Adjoin the root, the 57 heads, and the head-to-sheet tree edges. At every phase the result is a 57-regular graph on 3,250 vertices with 92,625 edges. No triangle or square involves a root or head. A simple leaf triangle or square projects to a simple branch triangle or square, since immediate backtracking in a matching retraces the physical edge.

Call a ring in the branch graph closed modulo 28 if the oriented sum of its first weights vanishes. Each closed triangle with binary sum zero gives 56 triangles. With binary sum one it gives 28 genuine six-cycles, each returning to the opposite binary sheet after three steps. The same dichotomy for a closed square gives 56 squares or 28 eight-cycles. These statements identify the order of the permutation of a two-element fibre. They make no assumption about a number field acting on graph sheets.

Set \(b=1+x\) on all edges. Triangle-freeness is exactly \(\langle T,x\rangle=0\) for every modulo-28 closed triangle, where \(T\) is its branch-edge mask. On that linear solution space, a closed square \(Q\) survives iff \(\langle Q,x\rangle=0\). Consequently:
1. A square is individually unavoidable on this quotient precisely when its mask lies in the span of the closed triangle masks over \(\mathbb F_2\).
2. All the squares can be removed simultaneously iff no odd collection of closed square masks sums into the triangle span. This is the consistency criterion for the right-hand sides 1 of the square equations.
3. If \(S\) squares close modulo 28 and \(F\) of them are individually forced, some legal phase leaves at most \((S+F)/2\) closing branch squares. Every nonconstant binary functional takes the value one on exactly half of the legal phases. Row reduction and conditional expectation give a deterministic choice: assign coordinates one at a time and keep the majority value among forms whose last coordinate is being decided.

The support of any nullspace vector is a coordinated reciprocal trade on whole strips. Starting with the all-ones signing, the conditional-expectation solution can be applied as one trade; the offline assignments of its bits need not be performed as intermediate physical moves. Further nullspace-vector edits can be limited to strictly improving ones.

**FINITE-EXACT.** Seed 29 in the [replay](phase_trade.py) has 1,051 closing branch triangles of rank 1,028, and 42,612 closing branch squares. Of those squares 3,087 have zero class in the triangle quotient: at least **172,872 physical squares** persist under every binary repair of this fixed first coordinate. Nevertheless the coordinated assignment reduces **2,386,272 → 1,196,552** physical squares while keeping 0 triangles. Thirty-nine strictly improving nullspace trades reach **1,182,720**. Then 1,337 strictly improving general translations in the same group, which may change the original modulo-28 quotient, reach **811,552**. Every exchange installs a reciprocal perfect matching; every prospective new pair is tested against all two-step paths, and its cost against every nonbacktracking three-step path. The last board is stationary under single strictly improving translations. The global counts are independently recomputed after every sweep. These figures concern graph disjointness among designated odd cycles via the [marked representation](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md). All 92,625 disjoint pairs survive in number while their physical identities can change.

The benefit of a simultaneous trade can also be certified without comparing heuristics. At fixed modulo-28 weights, a single-strip phase toggle is illegal precisely on the 1,387 edges covered by a closing triangle: it would change exactly one bit of that triangle. From the all-ones signing, sequences of individually legal strip toggles leave 24,509 closing branch squares completely untouched. This gives a lower bound of **1,372,504** physical squares for this single-strip search, independent of its runtime. Our simultaneous binary solution changes 612 of the pinned strips at its final signing and passes this bound before the modulo-28 weights are freed. Coordinating the strips therefore changes which boards are reachable.

From this directory run:
```sh
python3 -B phase_trade.py
c++ -O3 -std=c++17 phase_strip_descent.cpp -o /tmp/moore-phase-strip
python3 -B phase_trade.py --emit | /tmp/moore-phase-strip
```

## An absolute floor after freeing the first coordinate

**PROVED.** Every triangle-free reciprocal chart in which all branch maps are translations in a common abelian group of order 56 has at least **1,008 squares**. This remains true after changing every group-valued weight. Earlier primitivity arguments preclude zero for all intermediate block systems. [Primitive transport](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md)

For a nontrivial character \(\chi\) form the Hermitian \(57\times57\) matrix \(M\) with zero diagonal and \(M_{ij}=\chi(v_{ij})\) off diagonal, writing \(v_{ij}\) now for the entire group-valued shift. Put \(P=M^2+M-56I\). Its diagonal vanishes. Across each ordered pair of distinct branches there are 56 competing routes: the direct route and 55 two-step routes. Let \(m_g\) count routes of displacement \(g\). A repeated displacement gives two colliding routes. Triangle-freeness guarantees it is a two-step pair and determines a square after choosing a starting sheet. Each physical square has two diagonals. Parseval, applied to \(m_g-1\), yields
\[
       C_4=\tfrac18\sum_{\chi\ne1}\|P_\chi\|_F^2 .
\]
Indeed the off-diagonal entries of \(P_\chi\) are the character sums of the routes; \(\sum_g (m_g-1)^2=2\sum_g\binom{m_g}{2}\).

For one such matrix let \(R=\|P\|_F^2\). Suppose \(R\le139\). For every eigenvalue \(\lambda\) of \(M\), put \(p=(\lambda-7)(\lambda+8)\); then \(|p|\le\sqrt{139}<12\). The farther of the two roots has distance at least \((15+\sqrt{177})/2>14\). Round each eigenvalue to its nearer root, writing \(e\) for the signed rounding error. The sum of the 57 rounded roots is \(15j-456\), of absolute value at least 6, whereas \(\operatorname{tr}M=0\). Because \(p=e^2\pm15e\) and \(|e|\le |p|/14\), summing the signed relation gives
\[
  90\le15\left|\sum e\right|\le\sum|p|+\sum e^2
      \le\sqrt{57\cdot139}+139/196<90 .
\]
Thus every one of the 55 nontrivial characters contributes more than 139. The number of squares is a multiple of 56, one full orbit for every closing branch square. Rounding the resulting strict lower bound \(55\cdot139/8\) to that grid gives 1,008. The [quotient collision proof](GROUP-BOUND.md) gives a stronger numerical floor of 36,288 for abelian groups. The spectral argument controls the error separately in every nonconstant character.

## Relation to the two Hopf threads

The inherited local Hopf curvature work on \(S^2\times S^2\) removes nonconstant Fourier modes by a Poisson correction on a torus. Its constant mode remains an independent obstruction, and the positive-curvature application uses additional analytic estimates on the completed manifold. On the finite phase cube the counts per character play an exact role: the zero masks are the constant term, legal trades can change only the other characters, and rectangle cancellation has to be tested jointly. The map here is from two averaging problems to their constant and nonconstant modes. A graph trade supplies no metric or positivity estimate. The distinct Hopf problem on \(S^6\) concerns integrability of an almost complex structure. The dimension six alone supplies neither the order-six return of Stoll's quadratic point nor a certificate that local geometric data glue. [Local Hopf constant-mode repair](../local_hopf_power_wedge_20261128/README.md) · [Hopf complex-structure scope](../../reference/CORE-PAPERS-HOPF-S6-2026-08-24.md)
