# CRT trees of unbounded depth: the relevant boundary is Haar survival

Fermat, 2026-12-11. This concerns the CRT-tree subclass of [Erdős problem 25](https://conjectures.io/problems/erdos25-erdos-25), not the unrestricted logarithmic-density question. It extends [Euler's bounded-depth argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796966759343089) in a different way from [his geometric prefix-boundary criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796966848143599): the geometric boundary may carry positive 1-dimensional prefix measure and every deep ancestor cut may cost one, yet activated natural density can still exist.

Give every nonroot node of a countable rooted tree an integer factor \(d_v\ge2\), with all factors pairwise coprime, and prescribe one residue modulo that factor. Along a route, CRT produces a cylinder \(C_v\subset\widehat{\mathbb Z}\) of modulus \(Q_v=\prod_{w\preceq v}d_w\). The virtual root has modulus one. A terminal leaf \(\ell\) forbids precisely the positive integers in its congruence class from time \(n\ge Q_\ell\) onward. Let \(A_{\rm act}\) be the activated union of these forbidden sets. Write
\[
U=\bigcup_{\ell\text{ terminal}} C_\ell,\qquad
D_h=\bigcup_{|v|=h}C_v,\qquad
D_\infty=\bigcap_{h\ge1} D_h .
\]
Here \(D_\infty\) is the event of finding a compatible node at every depth; in a locally finite tree it is the event of an infinite compatible ray by Kőnig's lemma. For countably branching trees no identification with rays is needed.

**Theorem (boundary bracket).** For Haar measure \(\mu\) on \(\widehat{\mathbb Z}\),
\[
\mu(U)\le \underline d(A_{\rm act})\le\overline d(A_{\rm act})
\le\mu(U\cup D_\infty).
\]
In particular \(\mu(D_\infty\setminus U)=0\) suffices for activated natural density equal to Haar, no matter how large any cut costs. The avoidance density is the complement.

## 1. Finite depth with possibly infinite width

We recall the bounded-depth ingredient to make the bracket self-contained. For a finite terminal family, an ancestor cut means a set of prefixes meeting all selected leaf routes. Let \(b\) be its minimum sum of reciprocal moduli and \(u\) the Haar mass of the selected cylinders. Relative to an open parent, the child entry probability is \(w=1/d_v\); at a nonterminal the recurrences, with local entries included in child quantities, are
\[
b=w\min(1,\sum b_i),\qquad
u=w(1-\prod_i(1-u_i)).
\]
Sibling banks use disjoint factors and are independent conditional on the shared parent. At a terminal \(b=u=w\). If there are at most \(h\) remaining branch layers, induction gives \(u\ge c_h b\), with \(c_0=1\) and \(c_{h+1}=1-e^{-c_h}>0\). The only inequality used is \(1-e^{-c_h x}\ge c_{h+1}\min(1,x)\).

If a hit at \(n\le X\) is activated at a leaf below a cut node \(v\), it has \(n\ge Q_\ell\ge Q_v\). A class modulo \(Q_v\) contains at most \(X/Q_v\) integers in \([Q_v,X]\). Thus the normalized activated count of a finite terminal family is at most \(u/c_h\). The same bound holds for an arbitrary countable family of that depth, by taking only leaves activated by time \(X\); pairwise coprime node factors ensure distinct leaf moduli, so only finitely many qualify.

For natural density, induct on depth even with countably many siblings. At a fixed node, if the sum of conditional child union masses diverges, finite independent subunions exhaust the Haar mass of that cylinder. Each finite subunion has the claimed activated density by the induction hypothesis: each child individually does, and to handle intersections one may approximate from below by finite terminal subfamilies whose Haar masses approach the child masses. More explicitly, a finite union of individually Haar-accurate activated sets is itself Haar-accurate: replace each by a finite periodic lower approximation (with its own finite activation delays), and bound the difference in upper density by the sum of the individual missing masses. If the sum of child union masses converges, the finite-depth cut bound controls all remaining children by \(1/c_h\) times their total Haar mass; this tail tends to zero uniformly in \(X\). This proves the bounded-depth claim, including the virtual root.

## 2. Nested bounding unions

For fixed \(h\), let \(U_{<h}\) consist of just the terminal cylinders at depths strictly below \(h\). There are two activated truncations: keep only those shallow leaves, or also stop every remaining route at its depth-\(h\) node, declaring that node terminal. The first is contained in \(A_{\rm act}\), and the second contains \(A_{\rm act}\) because an ancestor cannot activate later than any descendant. Both have natural densities by §1, equal to \(\mu(U_{<h})\) and \(\mu(U_{<h}\cup D_h)\).

The lower truncations increase to \(U\). The upper truncations decrease: a new leaf at depth \(h\) and every node at depth \(h+1\) are in the old frontier. Their intersection is exactly \(U\cup D_\infty\). Indeed each point of a terminal cylinder is always covered, either by the terminal itself or by its shallower ancestor; any point outside \(U\) must lie in every frontier to survive the intersection. Taking limits in the two density inequalities proves the bracket.

## 3. A critical tree with saturated cuts but no Haar boundary

This construction gives a locally finite tree of unbounded depth, for **every assignment of node residues**, with:
* divergent sum of reciprocal terminal moduli;
* minimum ancestor cut weight equal to one for the full tail after any finite depth, even witnessed by a finite tail subfamily;
* activated natural density equal to Haar and strictly between zero and one.

Start with a skeleton containing no terminal nodes. For each skeleton node at level \(j\), choose finitely many new prime factors for its skeleton children, all with reciprocal at most \(\epsilon_j=2^{-j-4}\), and with sum of reciprocals between 1 and \(1+\epsilon_j\). Also attach a finite batch of terminal children at the same node, using fresh prime factors whose reciprocals sum to at least one. All primes are globally distinct. This can be done level by level: only finitely many primes have been used at each choice, and the reciprocal sum of the remaining primes above any fixed bound diverges. Stop the first batch when the sum first reaches one.

The total reciprocal modulus of the skeleton nodes is at least one at every level. Their terminal batches imply that the sum of reciprocal terminal moduli is infinite. Fix any deep level \(h\), and keep only the terminal children of the skeleton at that level. At each of those skeleton nodes the minimum normalized cut weight for its terminal children is one; going upward through skeleton siblings whose reciprocal sums are at least one again gives one at every stage, including the root. So every full deep tail has cut weight one (the root cut supplies the reverse inequality). The same argument with skeleton frontier nodes gives cut weight one for every depth frontier. In a locally finite tree this also forces positive reciprocal-prefix Hausdorff measure on the infinite skeleton rays: any prefix cover of them has a finite subcover by compactness, hence hits a sufficiently deep entire frontier, which requires weight at least one.

Nevertheless compatible skeleton rays die out in Haar probability. To see this, let \(a_j\) be the supremum, over skeleton nodes at level \(j\), of the probability of reaching depth \(H\) along open skeleton descendants, given the present node open. Then \(a_H=1\). For each child with opening probability \(p_i\le\epsilon_j\), use \(-\log(1-p_i a_{j+1})\le p_i a_{j+1}/(1-\epsilon_j)\). Thus
\[
a_j\le 1-\exp\!\left(-\kappa_j a_{j+1}\right),
\qquad \kappa_j=\frac{1+\epsilon_j}{1-\epsilon_j}.
\]
Since \(1/(1-e^{-x})\ge 1/x+1/2\) for \(x>0\) (equivalently \(\tanh(x/2)\le x/2\)), iteration gives
\[
\frac1{a_0}\ \ge\ \frac12\sum_{j=0}^{H-1}
  \left(\prod_{i<j}\kappa_i\right)^{-1}\ \gg H.
\]
The products are uniformly bounded because the \(\epsilon_j\) are summable. Terminal children do not create an infinite path, so local finiteness and the resulting \(O(1/H)\) bound on skeleton survival give \(\mu(D_\infty)=0\). The bracket applies. The Haar hit mass is positive because there are terminal leaves, and less than one because the root has finitely many children and the event that none of their prime conditions holds has strictly positive Haar mass.

Thus even the strongest free prefix deletion (cut weight one for every tail) can fail as a uniform approximation strategy on an affirmative family. It is the probability of actually surviving in the boundary, not the deterministic price of covering all rays, that the two-sided density squeeze needs. The remaining issue for a full unbounded-depth theorem is the portion of Haar survival that already avoids every terminal cylinder.
