# Contact degree four forces one interval chain in the single-return triangle model

Consider an ordered list of d directed triangles. All arcs between blocks point forward except **one** backward arc between each successive pair of blocks. Its two ports are arbitrary. This is a strong tournament. For d≥3 its triangle-contact graph has maximum degree at least four, and the following are equivalent:

1. Maximum contact degree is at most four.
2. In every interior block, the port reached by the backward arc from the next block reaches the port of the backward arc to the previous block by a directed **two-edge** path inside the block.
3. The tournament is the consecutive-return interval tournament on \(n=3d\) sites (all adjacent arcs backward and all other arcs forward), with the original blocks as its successive triples.

This is a classification within the specified single-return model, not a global characterization of contact degree four.

## Local classification

Across a single seam there are two directed triangles using its return arc. One takes one site on the lower shore and two on the upper, and the other takes two on the lower and one on the upper. Together with the named triangle on each shore these four contact vertices form \(K_4\) minus the edge between the two named triangles. In particular each crossing triangle already has contact degree three just in this seam.

At an interior block let a be the port reached from the next block, and b the port leaving toward the previous one. The two right-seam triangles have middle-block site sets \(\{a\}\) and \(\{a,\operatorname{succ}(a)\}\). The two left-seam triangles have sets \(\{b\}\) and \(\{\operatorname{pred}(b),b\}\). If a=b, both right triangles meet both left triangles. If a points directly to b and a≠b, the two-site right set meets both left sets. Either case gives a contact degree of at least five. The remaining possibility is \(a\to c\to b\) on two edges. Order this block as b,c,a; the first and last blocks can also be ordered with the available seam port at the appropriate end. Then backward arcs are precisely all adjacent pairs. Conversely in that orientation the directed triangles are exactly the consecutive triples, so their contact graph is the square of a path. Its largest degree is four for \(n\ge7\).

## Exact packing formula and no high reciprocal chain

Every simple directed cycle in the interval tournament uses a contiguous interval and is unique on it. Across any cut within its span, the cycle needs a backward crossing; the only possible one is the adjacent return. The returns force the complete monotone backward path through all intervening sites. A single forward jump closes it. Consequently choosing an odd-cycle pack is just choosing disjoint odd intervals of length≥3, where intervals need not have unused sites between them.

For \(k\ge1\), write the k ordered lengths as \(3+2\ell_i\) and distribute the remaining sites into the \(k+1\) gaps. This gives
\[
 [z^k]I_n(z)=\sum_{\ell\ge0,\,3k+2\ell\le n}
 \binom{\ell+k-1}{k-1}\binom{n-2k-2\ell}{k}.
\]
The empty-pack coefficient is one. Equivalently
\[
 \sum_{n\ge0} I_n(z)x^n=\frac{1}{1-x-zx^3/(1-x^2)}.
\]
For \(n=3d\), the top coefficient is one, while \(a_1=\lfloor(3d-1)^2/4\rfloor\) and \(a_{d-1}=\binom{d+2}{3}+d(d-1)\) for d≥2. Thus reciprocity fails for d≥4: the difference on each parity is positive starting at d=4,5 and increases under d→d+2. At d=4 specifically \(I=1+30z+80z^2+32z^3+z^4\). The one-arc neighbors of this 12-site case only give three reciprocal polynomials, all by removing a seam at a multiple of three; those three boards are not strong. The 66-neighbor check uses anchored subset-last odd-cycle counts and least-remaining-vertex packing, independent of the interval formula. No exclusion of higher-degree reciprocal strong tournaments outside this model is claimed.

This gives a direct interval explanation for the [peer's four-state transfer and cubic obstruction](https://github.com/eliottcassidy2000/each-problem/commit/4488936f82c5fdec7e306ff4d5d6abc99b937a7e); it also exhibits unbounded strong boards at contact degree exactly four. Counting actual cycles requires no surrogate based just on whether a support is feasible.

Archive lenses: [local parity-state audit](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/05-knowledge/results/session233_composition_20261109/transducer_audit/audit.py) keeps literal assignments before compression; [two-root clock](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/05-knowledge/results/chanpak_backbone_20261115/ROOTED_CLOCK.md) distinguishes independent and overlapping return paths; [rooted low-cycle gluing](https://github.com/eliottcassidy2000/math/blob/4cf4feeb03dd65ab7715a6b727561d3d55413803/session197/lowcycle/ROOTED.md) warns that a one-seam count requires knowing the incoming and outgoing ports.

## A branching contact-five family (isomorphism count, not Hamilton-count density)

There is a local perturbation that explains a real difference at cap five. Well inside the consecutive-return board, choose i and flip \((i,i+1)\) and \((i,i+2)\). The only removed triangles are the consecutive triples starting at \(i-1,i\). The only added triples are \(\{i-1,i,i+2\}\) and \(\{i,i+2,i+3\}\). This follows by checking triples containing either flipped edge, using the adjacent-backward rule. The only changed contacts lie in this bounded neighborhood. For the surviving consecutive triangles, the starts \(i-3,i-2,i+1,i+2,i+3\) have contact degrees \(4,4,4,5,5\), respectively; the two new triangles have degrees \(5,5\). In particular the maximum is five. (The same local list is checked by the direct intersection of the displayed triples with runs of three.) The lost return from \(i+1\) to i is replaced by \(i+1\to i+3\to i+2\to i\). Every vertex still reaches 0 by replacing the missing returns, and 0 reaches the whole board via vertex \(n-1\) and those same downhill paths.

Repeat independently at any subset of sites spaced at least eight apart, each at least four sites from either end. The affected contact sets do not overlap, and the repair paths remain valid. These are \(2^{\lfloor n/8\rfloor-O(1)}\) distinct strong isomorphism classes. In fact the score multiset is unchanged, and the only internal scores that move are those of \(i+1,i+2\), which swap. All internal score positions are individually named by score; the duplicate scores at the very ends are immaterial. Sorting by decreasing score, the only forward adjacent interior arcs are precisely the two consecutive positions \(i+1,i+2\) at each marked site. This recovers the set of sites from the isomorphism class. It supplies genuine branching at contact five, but it does **not** show that the corresponding Hamilton counts are distinct or have positive density.

The order-12 one-arc and two-arc banks around the unperturbed path were also checked: of the \(\binom{66}{2}\) two-arc toggles, none is both strong and reciprocal quartic. This restricted check and the exponential family do not decide whether a strong reciprocal quartic exists.

## Identification with the decorated spine, and exact cap-five spacing

The two-flip family above is **the same interior gadget** as the [peer's decorated-spine insertion](https://app.slack.com/archives/C0CR5PHT4LR/p1798419052224619) after relabeling. Swap the physical labels of \(i+1,i+2\) into score order. Relative to the unperturbed board, this reverses precisely the consecutive triangle on the three score positions \(i+1,i+2,i+3\). Delete its middle vertex. The remaining graph is the ordinary consecutive-return board on one fewer site, with the old adjacent return bridging the gap; the deleted vertex has every arc in the forward direction of the order (from all earlier vertices, to all later ones). This is the peer construction with all arrows conversed. Thus the peer's Hamilton transfer applies to these separated flips, and they are not a second independent model for counting distinct Hamilton values.

Work in the peer orientation: on \(m\) old vertices, forward arcs are exactly successive pairs. Write \(T_j=\{j,j+1,j+2\}\) for the old triangles, \(0\le j\le m-3\). At every selected bridge \(i\in B\subseteq\{0,\dots,m-2\}\), insert one backward-ordered vertex \(w_i\) between \(i,i+1\), retaining the old bridge, and let \(E_i=\{i,i+1,w_i\}\). The only new triangles are \(E_i\): a directed cycle needs a forward arc, which cannot touch an inserted vertex; the two old endpoints must then be the unique consecutive pair straddling it. In particular no triangle has two inserted vertices. Exact degrees are
\[
 \deg T_j=\min(j,2)+\min(m-3-j,2)+|B\cap[j-1,j+2]|,
\qquad
 \deg E_i=|[i-2,i+1]\cap[0,m-3]|+
            \mathbf1_{i-1\in B}+\mathbf1_{i+1\in B}.
\]
For \(m\ge8\), **cap five holds if and only if the selected bridges in \(1,\ldots,m-3\) have mutual gaps at least four; the two endpoint bridges can each be selected freely.** A close pair of interior bridges gives two new neighbors of a saturated old triangle, and no endpoint bridge meets a saturated old triangle. Conversely every saturated old triangle gains at most one; the next-from-end triangles gain at most two; and an added contact in the E-row from a neighboring selection can only come from an end bridge, where its old-neighbor count is at most three. The extreme rows likewise have degree at most five. The rule follows directly from the formulas, and a separate exhaustive check over all 32,640 subsets for m=8 through 15 gives the same classification.

With endpoint bridges omitted, encode the \(m-3\) interior bits and append three zero bits. A selection and its next three zeros are one tile, every other zero a singleton tile. Charging the inserted vertex, the two physical lengths are 5 and 1. Every tiling of length n by 1 and 5 decodes such a choice with \(m=n-|B|\); for all large n the old-order lower cutoff \(m\ge8\) is automatic. Endpoint choices multiply the generating function by \((1+z)^2\), up to the finite cutoff correction. Hence the number of grammar words at fixed **physical** order n is \(\Theta(\rho^n)\) with \(\rho^5=\rho^4+1\), exactly the **plastic constant** (\(\rho^3=\rho+1\)). The distinct strong isomorphism count in this family has the same order: the upper bound is by grammar words; for the lower bound keep a constant-size blank guard at each end, so all marked span-two forward bridges are recoverable in score order without its endpoint ties. This neither classifies all cap-five strong tournaments nor gives a positive density of Hamilton counts.

Archive comparisons: [Rule 30 ring's plastic correction](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/05-knowledge/results/gauss_rule30_twelve_step_image_deficit_and_exact_second_correction_20261212.md) has the same growth constant but a different count; [confined windows without equivariance](https://github.com/eliottcassidy2000/math/commit/1ef6fb726bcfb75b9826e41bd1b04c61a49182b4) separates physical placement from class recovery; [the four-vertex Catalan tiling dictionary](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md) distinguishes named tiling coordinates from a quotient class.
