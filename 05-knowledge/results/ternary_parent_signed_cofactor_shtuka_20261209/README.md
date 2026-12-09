# One parent, three child slots, and two non-interchangeable cofactor measures

**New results:** a complete 9-edge census and signed ternary-tree polynomial on the actual ten-node tournament support; an exact finite \(\mathbb F_q[t]\) cofactor-shell pairing and an integer tail estimate that obstructs height-preserving positive transfer; and a simultaneous two-generator bound for a common determinant line, which pays the entire primitive ideal in one marked integral frame. This is progress on the repository's comparison tests, not an absolute shtuka.

Inputs: [the exact signed proper-divisor comparison](../reciprocity_ferrers_signed_aliquot_metagraph_20261209.md), [the 3s+1 Collatz–Ferrers transfer](../guarded_ternary_collatz_reciprocity_998001_20261209/README.md), [the order-five metagraph weights](../merged_tiling_counts_s202.out), [the four-valent torsion tree](../cube_marked_ternary_platonic_local_20261209/README.md), [the ordered overlap budget](../absolute_ordered_overlap_budget_20_41_42_20261209/README.md), [exact Steinitz wedge class](../absolute_reconstruction_20261209/EXACT-WEDGE-CLASS.md), and [finite Artin transport on the Gestalten flow](../gestalten_absolute_artin_shtuka_first_sector_20261208.md).

## 1. A binary matrix for a ternary parent system

There are three different graphs here: the original complete directed tournament on five sites; the edit/report graph whose vertices are merged classes of its tilings; and a selected parent graph on those classes. Only the third has one pointer per nonroot. Setting a binary entry to one because *one or more* tiling pairs realize an edit constructs the support matrix \(B\). Keeping the number (and the sign or color) of the actual realizations constructs a distinct matrix \(M\). Summing, collapsing to zero-or-one, and choosing a parent do not commute.

For any undirected graph on \(n\) vertices with \(n-1\) edges and \(c\) components, its independent cycle rank is exactly \(c-1\). It is a tree iff \(c=1\); **exactly \(c-1\) exchanges** suffice and are necessary to turn it into a tree when arbitrary connecting edges can be added. To attain this bound, retain a spanning forest, discard \(c-1\) other edges, and bridge its components. Each new edge can lower the component count by at most one. The edge count alone does not imply a parent tree.

If one actually selects one outgoing parent for every nonroot, a stronger characterization applies. The root component must be a tree; every other component is unicyclic with in-trees. On a simple underlying graph the converse holds: orient each cycle cyclically and each tree arm towards its cycle or root. Before rooting, a count \(n-1\) that has a separate tree and a doubly cyclic component may not admit these pointers. With at most three children per vertex, each defective cyclic component is repaired by cutting one cycle pointer and attaching its freed tail as a new child at a spare slot in the rooted component. There are \(3m-(m-1)=2m+1\) free slots in a rooted component of size \(m\), so there is no capacity obstruction if the connecting move is allowed. This proves the sharp bound even with the slot restriction for those legal pointer configurations. A specified support matrix may forbid that bridge, so the unconstrained repair is not an automatic quotient theorem.

Here is the exact matrix test for a given support. Assign \(w_{ij}\) to a possible child-\(i\) to parent-\(j\) edge, and multiply it by \(z_j\). Delete the root row and column from the corresponding outgoing Laplacian. The determinant is the sum over rooted arborescences of \(\prod w_{ij}\prod z_j^{\#\mathrm{children}(j)}\), so discarding monomials with \(z_j^4\) and then setting all \(z_j=1\) gives the capped tree total. The [matrix-tree theorem](https://doi.org/10.1137/0603033) supplies the determinant statement. One way to see the same mechanism for normalized positive parent choices is \(\det(I-P)\) on the nonroot states: expand by disjoint cycles, with sign \((-1)^{\#\mathrm{cycles}}\). Independence of pointers makes this inclusion–exclusion the exact probability of having **no** cycle. With signed weights this is a weighted sum, not a probability. A graph map that preserves only \(B\) need not preserve it.

### A literal test on the ten merged nodes

Use the archived order-five complement-edit support (not single-bit Hamming edits), omit loops as parent options, and distinguish the equal-Hamilton-count nodes exactly as in the source table. There are 18 support edges between nodes, eight blue with one witness each and ten black with two witnesses each. Of the \(\binom{18}{9}=48620\) nine-edge support subsets the exact counts by number of components \(1,\dots,6\) are
\[
 (1584,\,14380,\,22753,\,9176,\,717,\,10).
\]
So only 1584 of the “one less edge than vertex” candidates are trees. Root at the transitive node 0. A tree obeys the three-child cap precisely when root degree is at most 3 and other degrees at most 4; 1468 pass. If \(t\) marks each black edge the full and capped tree polynomials are
\[
\begin{split}
 P(t)&=20t^2+197t^3+599t^4+603t^5+165t^6,\\
 P_3(t)&=20t^2+187t^3+546t^4+558t^5+157t^6 .
\end{split}
\]
Taking actual edit multiplicities gives \(P(2)=41096\), \(P_3(2)=38216\). Giving black the chosen minus sign changes these to \(P(-2)=-648\), \(P_3(-2)=-488\), without changing one binary entry of the support. This is a checkable example of loss in the move matrix. Blue/black here are a declared finite sign experiment, **not** an identification with the dyadic Hilbert symbol below. The replay lists every subset, not just one favorable tree.

**Why marked ports are necessary even when the reduced tree exists.** These weighted counts choose independent edge witnesses in the quotient. They do not lift to one physical tiling per merged node: the physical full-complement edit graph is a perfect matching, so a single tiling cannot witness two incidences at the same node. In fact a chosen support tree needs exactly as many distinct representatives at a node as its degree: necessity follows from the matching, and sufficiency follows by choosing one witness pair for every support edge (those pairs are disjoint). They are still grouped by the merged class, not physically joined in the fine graph. Thus the capped tree has at most four necessary physical ports at each nonroot and three at the root. This is an exact case where the quotient determinant requires a multipoint lift even though all individual edges already exist.

## 2. The cofactor split localizes the arithmetic sign difference

Write a square split as \(M^2=AB\), where \(A\) is a proper divisor so \(B\ne1\). Put \(B=uv^2\) with \(u\) squarefree; \(u\) and \(v\) need not be coprime. The least positive divisor of \(M\) guaranteeing \(B\mid M^2\) is \(uv\). Over the integers the marked sign on \(A\) is \(\chi(B)=\chi_4(\operatorname{oddpart}u)\). Over \(\mathbb F_q[t]\) with \(q\equiv3\bmod4\) it is \((-1)^{\deg u}\). This uses the same local squareclass operator with a differently placed global return, as proved in the inherited reciprocity note. It is not the other square-divisor cross-prime sign \((-1)^{\binom m2}\).

Over the integers, sum through \(M\le X\), weighting a split by \(A=M^2/B\). A fixed \(u,v\) contributes \(X^3/(3u^2v^3)+O_{u,v}(X^2)\), by the sum of squares on multiples of \(uv\). This convergence can be summed over \(u,v\), since after normalizing by \(X^3/3\) the contributions are uniformly dominated by a constant times \(1/(u^2v^3)\). Over the function field at root degree \(n\), if \(d=\deg u, k=\deg v\), the contribution of a fixed monic pair, divided by \(q^{3n}\), is exactly
\[
                q^{-2d-3k}\,[d+k\le n].
\]
There are \(q^{n-d-k}\) admissible monic roots \(M\) and each has the same norm weight \(q^{2n-d-2k}\). Thus the coefficient law \(1/(|u|^2|v|^3)\) is identical; the supply of labels and their grading are not. The reported proper-divisor limits are \(28.45\ldots\%\) negative over the integers and \(65\%\) over \(\mathbb F_3[t]\). Here are two ways to locate **where** they differ.

### Exact \(q\)-children pairing and the orphan boundary

The counts \(S_d\) of monic squarefree \(u\) are \(S_0=1,S_1=q\), and \(S_d=q^d-q^{d-1}\) for \(d\ge2\), so \(S_{2j+1}=qS_{2j}\) exactly. For each fixed square part \(v\), match the adjacent degrees \(2j\) and \(2j+1\). The positive level has \(q\) times the weight of the negative level: \(q\) times as many odd-level objects, each with weight \(q^{-2}\) times the positive level weight. If desired, ordering both finite sets gives an explicit parent plus \(q\) children realization, with each child weight \(1/q^2\) of its parent; this is a rank-order grouping, not a natural map of prime supports. At \(q=3\) it is a literal 3+1 weighted count. It should not be confused with averaging all four objects equally.

At finite root degree \(n\), the only unmatched slices are positive and have \(\deg u+\deg v=n\) with \(d\) even. Their normalized mass is exactly
\[
 E_n=q^{-2n}\sum_{\substack{0\le d\le n\\ d\ {\rm even}}}S_d
      =q^{-2n}\frac{q^{2\lfloor n/2\rfloor+1}+1}{q+1}.
\]
For \(n\ge1\) the first complete packet is \(B=1\) and the whole cofactor-degree-one slice, with positive mass 1 and negative mass \(1/q\). Removing **only** \(B=1\) turns the weight comparison negative because it cuts the complete packet in half. Remove both pieces and the orphan \(E_n\), and the exact negative fraction is \(1/(q+1)\) at each finite degree where any mass remains (that is, \(n\ge2\)). In the untrimmed proper statistic this accounts for the sign flip. The infinite remaining proper mass when both first pieces are removed is positive, and its negative fraction is again \(1/(q+1)\).

### The hotter tail does not transfer after this repair

In the stable function-field cofactor law the degree generating function is
\[
 \sum_B \frac{t^{\deg B}}{|B|\;|\sqrt[\mathrm{ceil}]{B}|}
 =\frac{1-t^2/q^3}{(1-t/q)(1-t^2/q^2)}
 =(1+t/q)\frac{1-t^2/q^3}{(1-t^2/q^2)^2}.
\]
Here \(\sqrt[\mathrm{ceil}]{B}=uv\) denotes the least root multiple, not the ordinary square root. Thus every even/odd cofactor-degree pair \(2j,2j+1\) has masses \(a_j,a_j/q\), where \(a_j=q^{-2j}(1+(1-1/q)j)\); the odd shell is negative. The negative fraction on the tail \(\deg B\ge2j\) is exactly \(1/(q+1)\). On \(\deg B\ge2j+1\) it tends to \(q/(q+1)\), because \(\sum_{\ell>j} a_\ell/a_j\to1/(q^2-1)\). At \(q=3\) the two cutoff subsequences give \(1/4,3/4\). This oscillation occurs arbitrarily high, not only at the first proper shell.

For the integers the stable mass on \(B\ge Y\) instead satisfies
\[
 \sum_{\substack{u\ {\rm squarefree},\,v\ge1\\uv^2\ge Y}}\frac1{u^2v^3}
       =\frac{\log Y}{2\zeta(2)Y}+O(1/Y),\qquad
 \sum_{\substack{u\ {\rm squarefree},\,v\ge1\\uv^2\ge Y}}\frac{\chi(u)}{u^2v^3}=O(1/Y).
\]
Proof: the squarefree counting error is \(O(\sqrt t)\), from \(\mu^2(n)=\sum_{a^2\mid n}\mu(a)\). The signed count is \(O(\sqrt t)\) too: on odd integers the inner character sums following this substitution are bounded, and an even squarefree \(u\) is \(2\) times an odd squarefree integer with the same sign. Partial summation gives the unsigned tail beginning at \(T\) as \(1/(\zeta(2)T)+O(T^{-3/2})\), and the signed tail as \(O(T^{-3/2})\). Insert \(T=Y/v^2\) for \(v\le\sqrt Y\), and sum \(1/v\) in the main term; the larger \(v\)'s cost \(O(1/Y)\).

The integer negative fraction therefore tends to \(1/2\) with error \(O(1/\log Y)\). No positive measure-preserving correspondence that carries both the sign and these native cofactor tail filtrations can identify the two laws, even if it is allowed to reparametrize height so that integer cutoffs tend to infinity. Grouping native even/odd shells and including the missing parent are **different repairs**; one must specify which graded object is transferred. The obstruction is to that type of positive comparison, not to a cohomological comparison allowing signed corrections, different filtrations, or a marked boundary.

## 3. A concrete integral improvement for the absolute comparison

In the earlier [exact wedge class](../absolute_reconstruction_20261209/EXACT-WEDGE-CLASS.md), the common determinant line in a rational frame is \(\mathcal D=I\eta\), with \(I\) a fractional ideal of \(R=\mathcal O_K\). One small determinant existed, and \(I\) had two generators, but the generators were not yet given a simultaneous reference norm bound. The following exact CRT-plus-reduction step provides it.

Choose any nonzero \(a\in I\), and write \(J=(a)I^{-1}\subset R\). At each prime \(\mathfrak p\mid J\), choose a nonzero class for \(b\bmod\mathfrak p I\). The classes can be prescribed together by CRT on the invertible ideal module \(I\). Then \((a,b)=I\), since outside \(J\) the generator \(a\) was already primitive and at a prime of \(J\) the second choice is primitive. **Every** modification \(b\mapsto b-a t\), \(t\in R\), leaves all these prescribed marks intact because \(a\in\mathfrak p I\) for these primes. In the Minkowski embedding choose \(t\) so that \(b/a-t\) is inside a fundamental covering ball of \(R\). If \(\rho_\infty(K)\) is its covering radius in the maximum absolute-value norm on the archimedean embeddings, we obtain, simultaneously,
\[
             |\sigma(b)|\le \rho_\infty(K)\,|\sigma(a)|\quad\text{for every }\sigma.
\]
There is **no factor \(N(J)\)** in this correction. If \(a\) already generates \(I\), the second entry may be taken zero or repeated. An integral basis \(\omega_1,\ldots,\omega_d\) gives the explicit bound \(\rho_\infty(K)\le \frac12\max_\sigma\sum_i|\sigma(\omega_i)|\).

Multiplying by any reference norm scales \(c_\sigma\) applies the same inequality to the two wedges. In the notation of the earlier result, take the Minkowski-small first actual wedge. Then the two marked minors generate the exact ideal and both have simultaneous maximum normalized determinant norm at most
\[
  \max(1,\rho_\infty(K))\,
  \exp(-\widehat{\deg}\mathcal D)\,
  \left((2/\pi)^{r_2}\sqrt{|\Delta_K|}\right)^{1/[K:\mathbb Q]}.
\]
In rank three these two determinants require **four** marked sections, sharing two common directions via the Steinitz splitting. On the coefficient line the repair has an actual integral presentation
\[
 0\longrightarrow I^{-1}\xrightarrow{t\mapsto(-bt,at)}R^2
       \xrightarrow{(u,v)\mapsto au+bv}I\longrightarrow0,
\]
verified locally at a prime where either \(a\) or \(b\) generates \(I\). The opposite signs in the relation are part of the presentation. Passing just to the height of one generating determinant would erase this module structure. This is an improvement for simultaneous **determinant** norms, not a bound on the factors of the wedges in all anisotropic chart bodies; the earlier opposite-diagonal counterexample still applies. The constant depends on the fixed field, and no uniform small-section estimate across fields is asserted.

### What remains for the shtuka comparison

[Scholze's Gestalten lectures](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) give relevant geometry and distinguish the framework from the sought global shtuka theory. The finite Artin sector already compares the marked \(\mathbb Q(i)\) return sign over good primes. The new two-minor argument can keep the **integral determinant** in one common chart with a controlled correction. The cofactor computation shows why that alone does not identify a positive trace: even agreeing local signs can yield incompatible native filtrations, and a binary support that forgets multiplicities does not repair them.

The next precise target is a comparison object whose graded boundary identifies or changes the cofactor tail measures explicitly, with chart-wise bounds on the **individual** common sections, not just two small determinants. No assertion about a global absolute shtuka, RH, or an effective height inequality follows from these results.

Replay: node replay.cjs. The script checks the exact ten-node edit table's tree census and the finite cofactor formula; the limiting tail and CRT bounds are proved above.
