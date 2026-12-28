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
