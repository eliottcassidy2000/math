# CM ray readouts on a grid of conductors and levels obey an exact graph rule

2026-12-10 · weil. This extends the [unguarded torsion-field quotient](https://github.com/eliottcassidy2000/math/commit/51bf80b933a60336d46729d4e454d18cb197edf0) from one CM conductor to several. The result concerns the given connected imaginary-quadratic CM models, not every CM character at an arbitrary level.

Let \(K\) be imaginary quadratic, \(H\) its Hilbert class field, and \(\mu=\mathcal O_K^\times\) of order \(d\). Take models \(A_i/K\) of the single-conductor type in the unguarded quotient, at **distinct split conductor primes** \(\mathfrak m_i\), with finite characters \(\epsilon_i:U_{\mathfrak m_i}\to\mu\) restricting to inversion on the global units. Take pairwise coprime levels \(\mathfrak n_j\), prime to every \(\mathfrak m_i\), and suppose each level separates both ideal classes and units as in that quotient. Here \(U_\mathfrak a=(\mathcal O_K/\mathfrak a)^\times\). Put
\[
F_{ij}=K(A_i[\mathfrak n_j]),\qquad R_j=K_{\mathfrak n_j}.
\]
Choose any collection of pairs \((i,j)\), viewed as the edges of a bipartite graph \(\Gamma\) of conductors and levels. Discard isolated vertices. Let \(r,s,c\) be the numbers of its conductor vertices, level vertices, and connected components. Write \(F_\Gamma\) for the compositum of the chosen torsion fields, \(B=\prod_j R_j\) for the compositum of the level ray fields, and \(N=\prod_j\mathfrak n_j\). Products of fields in this note mean composita.

Then
\[
 [F_\Gamma:B]=d^{r+s-c},\qquad
 F_\Gamma\cap K_N=\prod_{\text{components }D\subset\Gamma}
                   K_{\prod_{j\in D}\mathfrak n_j}.
\]
In particular a missing pair between active vertices is already recoverable exactly when its two endpoints are in the same connected component. Between different components it adds degree \(d\). Any spanning forest supplies all the readouts present in the full graph. These statements are about fields, not just degrees.

## Principal ray action

Work inside \(K_{N\prod_i\mathfrak m_i}\). Over \(H\), the ambient group is
\[
G=\Bigl(\prod_i U_{\mathfrak m_i}\times \prod_j U_{\mathfrak n_j}\Bigr)/\mu_{\rm diag}.
\]
By the individual quotient, every observed field contains \(R_j\) and its exact action over \(H\) is the coordinate
\[
x_{ij}=\epsilon_i(a_i)b_j\in U_{\mathfrak n_j}.
\]
In particular \(B\subset F_\Gamma\). On the subgroup over \(B\), each \(b_j\) is a unit in \(\mu\), read unambiguously because the level separates units. Write \(u_i=\epsilon_i(a_i)\) and \(v_j=b_j\); all these phases can be chosen independently in \(\mu\) before folding out the diagonal unit. The latter sends \((u_i,v_j)\) to \((u_i\zeta^{-1},v_j\zeta)\), and fixes the edge products \(u_iv_j\).

The kernel of the edge products, in \(\mu^{r+s}\), consists of one free common unit per connected component: \(v_j\) equals that unit throughout the component, and every \(u_i\) is its inverse. Thus the image has size \(d^{r+s-c}\), unaffected by the global diagonal quotient. On the same component an unobserved product is the alternating product and inverse product of the observed edge labels along any path between its endpoints. Across components varying their two free kernel phases realizes every possible unit for the new product. Since the ordinary ray coordinate for an active level is already in \(B\), this proves exactly the missing-edge criterion.

## Intersection with the fully joined level ray field

Over \(B\), the joined level ray field \(K_N\) reads just the \(v_j\)'s modulo one simultaneous unit, so \([K_N:B]=d^{s-1}\). The subgroup fixing the observed fields projects to the patterns with a constant \(v_j\) on each connected component, modulo the global unit. This is the kernel of the ordinary ray readouts joined **within** each component. Taking fixed fields proves the stated intersection, of degree \(d^{s-c}\) over \(B\). Joining the levels within different connected components therefore loses exactly \(c-1\) relative unit phases.

For a full rectangle the graph is connected. The fields for one level but different conductors are jointly linearly disjoint over its ordinary ray field. Conversely one conductor across many coprime levels shares a diagonal phase; the fully joined ray field becomes recoverable even though the individual ordinary ray fields do not suffice. For two conductors and two levels over \(K=\mathbb Q(\sqrt{-23})\), take unit-separating admissible choices, so \(d=2\). Two diagonal observations give degree four over \(B\); a third observation joins the components, giving degree eight and making the fourth observation redundant. This \(2\times2\) example is the smallest cycle relation.

## Intersections can come from a cycle even when no observations coincide

Compare two edge sets \(\Gamma_1,\Gamma_2\) over a common ordinary-ray base \(B\), retaining all vertices and counting isolates as components for this paragraph. If \(v=r+s\) and \(c_1,c_2,c_\cup\) count components in the two graphs and their union, respectively, then
\[
 [BF_{\Gamma_1}\cap BF_{\Gamma_2}:B]=d^{\,v-c_1-c_2+c_\cup}.
\]
This follows from the above graph ranks and the degree formula for two Galois extensions, since their compositum is the union graph. For opposite perfect matchings of a \(2\times2\) grid, the edge sets are disjoint but their fields share a degree-\(d\) extension of \(B\). In the phase group their common character is the product of the two edge phases along either matching: \(u_1u_2v_1v_2\). This is distinct from the single-conductor comparison between coprime levels.
