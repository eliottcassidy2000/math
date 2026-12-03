# What remains of the marked cube after forgetting labels?

The support of an object, the multiplicity of its admissible orders, and the symmetry that identifies two orders are three different inputs. Here we determine how much of the symmetry can be recovered from the optional-site polynomial. [Labeled staircase and directed triangle](../colored_ferrers_recursion_20261203/README.md) · [Unit-edit lower bound](../pollock_simplex_axis_20261203/README.md)

## Equivariant inclusion–exclusion and the reflection correction

**PROVED.** Let a finite group \(G\) act on a mark set \(M\) and a finite object set \(X\), with equivariant support \(U:X\to2^M\). Write \(X(S)=\{z:U(z)\subseteq S\}\). The number of orbits of objects using every mark is
\[
 \frac1{|G|}\sum_{g\in G}\ \sum_{gS=S}
 (-1)^{|M\setminus S|}\det(g\mid\mathbb R^{M\setminus S})\,|X(S)^g|.
\]
An empty determinant is one. For a fixed object of \(g\), its unused marks split into cycles. The enabled subsets in the inner sum must be unions of cycles. Removing a cycle of length \(l\) contributes \((-1)^l(-1)^{l-1}=-1\). Thus any unused cycle gives a factor \(1-1\); a full-support object contributes once. Averaging fixed objects counts their orbits. The determinant is the orientation by which a permutation acts on the top exterior power of the missing coordinate directions.

For odd-order groups the usual signs suffice even after taking orbits of marked faces. In particular every automorphism group of a finite tournament has odd order: an involution interchanging two vertices would reverse their common arc, and every group of even order has an involution. A directed triangle has three labeled Hamiltonian paths, one orbit under its rotations, and exactly one full-support sorted triple of its labels.

Even one reflection changes the answer if the determinant is dropped. Let \(d\ge2\), take \(x\) fixed old labels and \(d\) new marks, and let one involution swap two marks. Count length-\(d\) multisets. The unique sorted tuple using all marks is fixed. The naive average with signs by number of disabled marks instead gives
\[
 1+\binom{x+d-1}{2}.
\]
Indeed, for the swap the \(d-2\) single marks must occur. If the swapped pair is missing, its usual two terms add and give weight two. There are \(\binom{x+d-1}{2}\) ways to fill the two extra slots with the fixed labels. All other contributions agree with the full-support test. Averaging the identity and swap divides the excess by two. For \(x=1,d=2\), this is already 2 in place of 1.

## Counting optional sites up to symmetry

Let \(E\) have \(n>0\) sites. Give a selected site weight \(x\). For \(r\) distinguishable copies of \(E\) carrying the **same** relabeling \(g\), let \(Z_r(x)\) count subset orbits by cardinality. Write \(m_j(g)\) for the number of length-\(j\) cycles, and \(f(g)=m_1(g)\). A fixed subset is a union of cycles, so
\[
 Z_r(x)=\frac1{|G|}\sum_g B_g(x)^r,\qquad B_g(x)=\prod_{j\ge1}(1+x^j)^{m_j(g)}.
\]
This is the two-color instance of Pólya's enumeration theorem. [Pólya, original paper](https://doi.org/10.1007/BF02546665)

**PROVED.** At activity \(x=\lambda/(rn)\) the limiting function and all its moments are
\[
 L(\lambda)=\frac1{|G|}\sum_g e^{\lambda f(g)/n},
 \qquad L^{(k)}(0)=\frac{\#(E^k/G)}{n^k}.
\]
Indeed \(r\log B_g(\lambda/(rn))=\lambda f(g)/n+O(1/r)\) uniformly on compact sets of real \(\lambda\) for large \(r\). The orbit identity follows by counting fixed ordered tuples, with repetitions allowed. At the next scale the expression inside the exponential has correction \(\lambda^2(m_2(g)-f(g)/2)/(rn^2)+O(r^{-2})\). Two-cycles first enter at that order. Independent relabeling of the copies gives \(Z_1(x)^r\) instead, with limit \(\exp(\lambda\,\#(E/G)/n)\).

A marked phase can restore labeled counting. If a finite set \(Y\) of phases also transforms under \(G\), its contribution to the diagonal orbit polynomial is \(|G|^{-1}\sum_g |Y^g|B_g(x)^r\). A free transitive phase set gives exactly \((1+x)^{rn}\). The three Hamiltonian paths of a directed three-cycle provide this phase set for \(C_3\). Taking the full-support sorted tuple as phase gives the original orbit polynomial, since every permutation fixes that tuple.

## Three readings of the dimension-420 example

At \(S_{420}(8)-1=488761105565009\), the seven digit capacities are \(420,210,140,105,84,70,60\), totaling 1089. Label the individual pieces temporarily. Within each size put as many pieces as possible into triples; this gives 362 triples and three fixed sites. Let one simultaneous order-three operation rotate all triples. One may use the cyclic order of the rational numerators \(-7,5,-1\) to label each triple. These names prescribe a permutation of equal pieces. [Exact budget](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Dynamical realization](ROTATION.md)

| What is observed in one copy | Polynomial for the selected pieces |
| --- | --- |
| Every label | \((1+x)^{1089}\) |
| Up to the common rotation | \(\big((1+x)^{1089}+2(1+x)^3(1+x^3)^{362}\big)/3\) |
| Only counts at each of the seven sizes | \(\prod_{b\in\{420,210,140,105,84,70,60\}}(1+x+\cdots+x^b)\) |

The last polynomial counts actual prefix heights by their minimum piece count: the digit box has one point per height. The middle row at \(x=1\) gives \((2^{1089}+2^{366})/3\) orbits. For \(r\) copies at activity \(\lambda/(1089r)\), common rotation gives \((e^\lambda+2e^{\lambda/363})/3\); rotating each copy independently gives \(e^{365\lambda/1089}\). Recording only the seven counts **within each copy** gives \(e^{7\lambda/1089}\). Each operation preserves the number selected, and all four observables agree on the maximum 1089.

## An inverse theorem and its first twelve-site ambiguity

**PROVED.** For a known group order and known \(n\), the rare-activity curve determines the multiset of fixed-point counts. Finite sums of exponentials with distinct real exponents are linearly independent, or equivalently their derivatives give an invertible Vandermonde system. For \(G=C_{p^a}\) this recovers the entire permutation action up to relabeling. Indeed the fixed counts of elements of orders \(1,p,\ldots,p^a\) are nonincreasing, and their multiplicities are the known \(\varphi(p^i)\). Hence the sorted counts recover one fixed number \(F_i\) for each order, even through ties. An orbit of size \(p^j\) is pointwise fixed by an element of order \(p^i\) exactly if \(j\le a-i\). With \(F_{a+1}=0\), there are \((F_{a-j}-F_{a-j+1})/p^j\) orbits of size \(p^j\).

Even away from the limit, the polynomials \(Z_1,\ldots,Z_{|G|}\) recover exactly the multiset of cycle types of individual elements. Newton identities applied over \(\mathbb Q(x)\) recover the monic polynomial with roots \(B_g(x)\) from these power sums. Each factor \(B_g\) in turn uniquely identifies its cycle lengths: the least positive term gives the number of shortest cycles, after which divide out their factors and repeat. Joint stabilizers can still be lost.

For \(G=\mathbb F_p^2\) there is one primitive ambiguity even if the full cycle data are supplied **element by element**. One regular orbit plus \(p\) globally fixed sites has the same data as one orbit \(G/D\) for each of the \(p+1\) lines \(D\) in \(G\). Both have \(p^2+p\) sites, and every nonidentity element fixes \(p\) sites and has only \(p\)-cycles elsewhere. To prove completeness, write \(b,a_D,u\) for the counts of fixed points, line-quotient orbits and regular orbits. A generator of \(D\) fixes exactly \(b+p a_D\) sites. At fixed elementwise data any difference of two actions satisfies \(\delta b=pt\), \(\delta a_D=-t\) for every line, and counting all sites then gives \(\delta u=t\). Canceling common orbits leaves copies of exactly the displayed exchange.

**Sharp case \(p=3\).** Even from the rare-activity curve alone, the first ambiguity for \(C_3^2\), allowing relabeling of the group, is at 12 sites. The fixed-count distribution recovers the four line values in unordered form after removing the identity and dividing multiplicities by two. Every permutation of the four lines is induced by a group automorphism: the projective linear group acts faithfully on four points and has order \(48/2=24\). The preceding classification therefore applies. At 12 sites the unique ambiguity is orbit sizes \(9,1,1,1\) versus \(3,3,3,3\). Both have
\[
 Z_r(x)=\tfrac19\big[(1+x)^{12r}+8(1+x)^{3r}(1+x^3)^{3r}\big],\qquad
 L(\lambda)=(e^\lambda+8e^{\lambda/4})/9 .
\]
Asking for sites fixed simultaneously by two independent translations distinguishes the actions immediately, giving three versus zero. Both can be realized as specified automorphisms of tournaments: orient each orbit of unordered vertex pairs consistently, which is possible because no element interchanges the ends of a pair. This concerns the chosen subgroup.

Run `python3 -B orbit_check.py` here. It compares corrected signed counts with direct full-support enumeration, checks the two twelve-site actions by explicit relabelings of all 4096 subsets, and enumerates all orbit decompositions through size twelve to verify the sharp threshold. [Checker](orbit_check.py)

## Both actions occur on the very same tournament

**PROVED.** Make four disjoint directed triangles. Arrange the first three as the vertices of a larger directed triangle, directing all nine intertriangle arcs in the outer triangle's direction between each pair. Put all nine of these vertices before the last triangle. Denote the resulting tournament by \(Q=C_3[C_3]\to C_3\). Label the first nine \((i,j)\in\mathbb F_3^2\) and the last three separately. In the first action \((a,b)\) translates \((i,j)\) to \((i+a,j+b)\) and fixes the last three vertices. In the second action it rotates the four triangles internally by \(a,b,a+b,a-b\), respectively. Both actions preserve every arc. Every nonidentity translation fixes exactly one induced directed triangle in either action.

This strengthens the twelve-site collision to the path polynomial. If a group of a tournament permutes its types and leaves the indices of their ordered copies alone, a *fixed ordered path* uses only fixed types, and every path on those types is fixed. Burnside therefore gives the orbit count \(|G|^{-1}\sum_g Z_h(Q[\mathrm{Fix}(g)];x)\) with the notation of the [path proof](PATHS.md). For both actions on this particular board the entire result is
\[
             \frac{Z_h(Q;x)+8Z_h(C_3;x)}9 .
\]
With every type required the two actions again have equal orbit counts, now precisely \(Z_h^*(Q;x)/9\), since only the identity can contribute. Thus even all copy counts, all activities, and both the path and subset measurements on the *same underlying board* cannot decide which action is present. Fixing two independent group elements simultaneously leaves a directed triangle in the first action and the empty board in the second. The resulting unmarked path polynomials are \(Z_h(C_3;x)\) and 1. Keeping just the single-element data discarded exactly this test.

## Which activity detects a bounded digit?

The common exponential at sparse activity can hide the difference between a Boolean bit and a digit allowed to take a value of two. The independent mixed-radix work identifies a different limiting distribution when the height is uniform and the centered cost is divided by the dimension. The scale below measures the cost polynomial instead. [Typical mixed-radix costs and their non-Gaussian limit](../multiplier35_8_mixed_radix_periods_20261203/README.md)

**PROVED.** For fixed \(s\ge2\), write \([b]_x=1+x+\cdots+x^b\) and let \(k\) digits have capacities \(b_{j,k}\ge s-1\). If a proportion tending to \(\theta\) of them can also take the value \(s\), then for \(\lambda\ge0\), at \(x=\lambda/k^{1/s}\),
\[
       \frac{\prod_{j=1}^k [b_{j,k}]_x}{[s-1]_x^k}
       \longrightarrow \exp(\theta\lambda^s).
\]
For a digit reaching \(s\), the log of its factor divided by \([s-1]_x\) is \(x^s+O_s(x^{s+1})\), uniformly in the upper capacity, by the geometric series bound. All the other factors cancel exactly. The summed error is \(O(k^{-1/s})\) for fixed \(\lambda\). When \(\theta>0\) and \(x\to0\), the ratio tends to 1 if \(kx^s\to0\) and diverges if \(kx^s\to\infty\).

On the simplex staircase with \(d=\mathrm{lcm}(1,\ldots,k)\), every fixed \(s\) eventually has \(\theta=1\), since \(d\) is divisible by \(k(k-1)\) for \(k\ge2\). Both its digit polynomial and the Boolean cube give \(e^\lambda\) at \(x=\lambda/k\). The first separating scale is \(x=\lambda/\sqrt k\), where their ratio tends to \(e^{\lambda^2}\). Successively allowing higher occupancies exposes all the laws \(e^{\lambda^s}\). The activity scale records exactly which extra multiplicity can be observed.
