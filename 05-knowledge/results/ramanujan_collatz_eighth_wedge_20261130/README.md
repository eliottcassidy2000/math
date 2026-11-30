# One eighth of a table, one blue line, two very different spectra

2026-11-30. **PROVED:** coordinate and reflection receipt, exact spectra of the affine incidence graphs at all odd moduli, and a quantitative nonexpansion result for symmetrized signed Collatz residue walks. **CITED:** Ramanujan convention and the optional projective expansion comparison. No individual Collatz convergence, Chan–Pak coverage, or degree-57 existence claim.

## 1. The table and the first blue board really fit, but the reflections differ

The archived [tiling wedges](../tiling_modular_atoms_20261003.md) recover multiplication from row sign, column sign and transpose; the [signed Collatz table calculation](../chanpak_collatz_norm_clock_20261115/TABLES.md) retains additive sign and exact halving. The [first-gate journey](../metagraph_gate_journey_exponential_shell_20261130/README.md) supplies the native transitive move. Keep these three objects separate: a modulus and its table, a **framed** orientation of a tournament, and a graph on selected residues (or on points and lines).

Let the modulus be \(q=2m+1\). The nonzero residue pairs have signed-transpose fundamental wedge
\[
 W=\{(a,b):1\le a\le b\le m\}.
\]
Every entry is recovered by choosing signed representatives of its two indices, sorting their absolute representatives, multiplying the two signs into the stored product, and handling the zero axes separately. There are \(m(m-1)/2\) orbits of size eight and \(m\) of size four. Thus “one eighth” is an orbit statement, not the exact fraction of stored nonzero cells: that fraction is \((m+1)/(8m)\).

There is a whole-wedge coordinate match with the **free** tiles on a tournament of order \(n=m+2\), with path \(0,\ldots,m+1\):
\[
 (a,b)\longleftrightarrow(a-1,b+1).
\]
Indeed these are exactly the pairs at least two apart. The transitive tournament reads the all-forward board; its unique first native move complements all those bits, fixes the path, and lands at the first intransitive class. This works on the entire wedge with no restriction on primality. For \(q=11\) this is literally the 15-cell order-seven board, and for \(q=9\) the 10-cell order-six board.

Let \(\alpha=m+1\). Blue reflection sends \((a,b)\) to \((\alpha-b,\alpha-a)\). The two modular products differ by
\[
 ab-(\alpha-b)(\alpha-a)=\alpha(a+b-\alpha).
\]
Since \(\alpha\) is a unit modulo \(q\), equality holds **only on the fixed tile line** \(a+b=\alpha\). Thus the native first move is blue because its binary boards are constant, not because the multiplication labels are unchanged under the tournament reflection. The product changes by a linear, signed diagonal label. This is the precise alignment of geometry and the missing sign: the table reconstruction signs and the tournament orientation bits are separate information.

For odd integer input \(x\), an actual signed Collatz edge is \(x\mapsto (3x+\epsilon)/2^k\) at the integer valuation \(k=v_2(3x+\epsilon)\), with \(\epsilon=\pm1\). Modulo any odd \(q\) it is an affine row
\[
 x\mapsto a x+b,\qquad a=3\cdot2^{-k},\quad b=\epsilon\cdot2^{-k}.
\]
The wedge computes the product and the marked intercept completes the row, including axes if needed. It does not compute the valuation from \(x\bmod q\). This refines the earlier exact signed centre work without turning an odd-modulus reduction into an integer trajectory.

## 2. A genuine Ramanujan graph read from the same table

Use the [Lubotzky–Phillips–Sarnak convention](https://doi.org/10.1007/BF02126799): for a connected \(d\)-regular bipartite graph, exclude the two trivial eigenvalues \(\pm d\), and bound all other absolute eigenvalues by \(2\sqrt{d-1}\). Over \(R=\mathbb Z/q\mathbb Z\), form the simple bipartite incidence graph with point vertices \((x,y)\) and line vertices \((a,b)\), and edge precisely when \(y=ax+b\). The multiplication wedge plus addition reconstructs every adjacency; no field assumption is needed. Every vertex has degree \(q\).

**Exact spectrum for every odd \(q\).** Fourier-decompose in the shared translation of the point height \(y\) and intercept \(b\). On mode \(k\bmod q\), the point/line incidence acts on \(q\) functions of the remaining coordinate by the matrix \(F_k=(e^{-2\pi i kxa/q})_{x,a}\). Its Gram has entry \(q\) exactly when \(k(x-u)=0\) modulo \(q\), and 0 otherwise. With \(g=\gcd(k,q)\), the Gram is a permutation of \(q/g\) diagonal blocks \(qJ_g\), yielding eigenvalue \(qg\) with multiplicity \(q/g\), plus zeros. At \(k=0\) this gives the sole singular value \(q\) coming from the constant vector. The adjacency spectrum consists of the positive and negative singular values and zeros; connectivity follows because the top value \(q\) has multiplicity one.

For prime \(p\), all nonzero modes have \(g=1\), so the largest nontrivial absolute eigenvalue is \(\sqrt p\). At \(p=5\) the graph is exactly the cross panel in [Hafner's affine account of Hoffman–Singleton](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/), before adding the internal pentagons and pentagrams; compare the [recursive Moore encoding](../moore_recursive_tournament_encodings_20261130/README.md). The prime-field Gram here is the entrywise radius-two uniformity \(pI+J-\operatorname{diag}(J_p,\ldots,J_p)\).

For composite \(q\), let \(r\) be its least prime divisor. The largest nontrivial absolute eigenvalue is \(q/\sqrt r\), achieved by any character whose index has gcd \(q/r\). The Ramanujan inequality becomes \(q/r\le4-4/q\). For odd composite \(q\) the quotient \(q/r\) is odd and at least \(r\), so \(q=9\) is the only possibility and indeed works. **Hence this table-incidence construction is Ramanujan exactly at the odd primes and 9.** At 9 its largest nontrivial square is 27 versus the allowed 32, while 15 and 21 already fail. The obstructing composite modes are precisely characters that fail to separate some columns because the row differences are zero divisors.

This bridge depends on including every additive translate of every row. It is not a spectral theorem about the native tournament metagraph itself. In the other direction, the adjacency polynomial of a Moore graph is stronger than a Ramanujan bound: on centered vectors it fixes the two eigenvalues individually. In particular the hypothetical degree-57 graph would have the stronger absolute bound 8, already below \(2\sqrt{56}\).

## 3. The small Collatz walk does not inherit that expansion

For odd \(q\) coprime to 3, let \(f_\pm(x)=(3x\pm1)/2\) on \(R\). Forget the integer valuation gate, and allow both maps and their inverses with multiplicities, obtaining a symmetric 4-move adjacency \(A\). This is a residue multigraph operator (loops and duplicate labels allowed). It is connected because \(f_+\circ f_-^{-1}\) is \(x\mapsto x+1\). Connectivity does not imply expansion.

Write \(a=3/2,\ b=1/2\) modulo \(q\), and \(e_j(x)=e^{2\pi ijx/q}\). The two forward pullbacks together send \(e_j\) to \(2\cos(2\pi bj/q)e_{aj}\). For \(L\ge1\) and \(q>3^{L+1}\) take the \(L+1\) distinct nonconstant frequencies
\[
 j_t=2^{L+1-t}3^t,\qquad 0\le t\le L.
\]
They run along one multiplicative orbit segment. All are even, so \(bj_t=j_t/2\) modulo \(q\), and their angles are small. There are no additional edges of the compressed operator between these frequencies: multiplication by \(a\) takes each to its successor, and the last to \(3^{L+1}\), outside the segment. The symmetric restriction is thus a weighted path, with each weight at least \(2\cos(2\pi 3^L/q)\) in the positive regime. Test against the positive sine eigenvector of the ordinary path to get
\[
 \lambda_2(A)\ge 4\cos(2\pi 3^L/q)\cos(\pi/(L+2)).
\]
Taking \(L=\lfloor\frac12\log_3q\rfloor\) as \(q\to\infty\) gives \(4-O(1/\log^2 q)\), against the Ramanujan benchmark \(2\sqrt3\). For a concrete cutoff, \(L=5\), \(\pi^2<10\) and \(\cos x\ge1-x^2/2\) give a lower bound strictly above \(2\sqrt3\) whenever \(q\ge6000\) and \(q\) is coprime to 6. So even at primes, table recovery plus signed affine walking is not enough for expansion. These are actual low Fourier modes, not numerical evidence of a small gap.

There is a useful robustness check for other fixed finite valuation menus. With \(K\) the largest allowed exponent, use the frequency box \(2^{K+i}3^j\) for \(0\le i,j\le M\) and \(M\) a sufficiently small constant times \(\log q\). The six-adic sizes are \(O(\sqrt q)\), including images under each fixed slope. Every forward map with valuation \(k\) shifts the grid by \((-k,1)\), with phase \(O(q^{-1/2})\). Test the Hermitian walk on a product of two normalized sine vectors padded by zero outside the box. A unit shift of this vector has squared \(L^2\) displacement \(2(1-\cos(\pi/(M+2)))\); by the triangle inequality, the fixed shift \((-k,1)\) has squared displacement \(O_K(M^{-2})\). Thus the unoriented shifted inner products are \(1-O_K(M^{-2})\), while real affine phases lose only \(O(q^{-1})\). The normalized operator again has a nonconstant Rayleigh quotient \(1-O_K(\log^{-2}q)\). This applies to a fixed symmetrized menu, not to the deterministic map that chooses a valuation from integer input.

**A concrete change that does give expansion.** At prime \(p\ge5\) add inversion \(J:x\mapsto-1/x\) and include infinity, treating the five labeled moves as permutations of \(\mathbb P^1(\mathbb F_p)\). Translation \(T:x\mapsto x+1\) is a two-move word in the signed maps, and \(T,J\) are the reductions of generators of \(\mathrm{SL}_2(\mathbb Z)\). The \((T,T^{-1},J)\) walk on the projective line inherits a uniform upper gap from the [Bourgain–Gamburd Cayley expansion theorem](https://annals.math.princeton.edu/2008/167-2/p07), by taking the projective permutation representation inside the regular representation; inversion is involutive on the projective line. Compare Dirichlet energies: the squared displacement for a length-two word is at most twice the sum of the two squared displacements, since the permutations are unitary. Thus the augmented five-move walk inherits a uniform upper gap (and its lazy version is an expander). No Ramanujan bound is inferred for this augmentation. It describes exactly which extra projective operation defeats the affine obstruction.

## Replay

Run python3 replay.py and python3 -O replay.py. It reconstructs signed table cells, confirms mirror discrepancies and actual integer valuation examples, checks literal point/line common-neighbor counts at prime and composite moduli, and checks the rational witness for the four-move lower bound. The Fourier proofs, not the finite examples, establish the classified spectra and their limits.
