# Cap-eleven dense-block removal begins: every 18- and 17-face K6 block

23 Dec 2026. Extends [two/three residual block gluing](https://github.com/eliottcassidy2000/math/commit/aefebc56857e271ee0a537f04e020192a8f916cd) and the [costed boundary relation compiler](https://github.com/eliottcassidy2000/math/commit/5219494ddcd3d3f934a1cf3e669cb4cd9d6d6bf0) to a higher ambient cap. No theorem about general cap eleven is claimed.

**Theorem.** In a minimal triangle-palette nonselector of maximum vertex incidence eleven, every six-site induced palette with exactly eighteen or seventeen allowed faces is removable/therefore impossible. Any subset with nineteen or twenty faces already contains K6-minus-one, hence by minimality is the obstruction itself. This is a local structural theorem beyond the sharp unrestricted incidence-only bound nine.

### Eighteen faces: analytic
For two omitted triples on six sites, exterior residual budget is r_i=1+#omissions through i, at most3. If zero or one vertex lies in both omissions, Euclid's universal gluing theorem for at most one residual-three site applies. If two vertices lie in both, there are exactly four potentially active sites (remaining two sites have residual1 and cannot have cross pairs in a minimal nonselector). Euclid's two-exception analysis leaves only an odd-lobed dumbbell at one exterior mark as a possible obstruction. Two simple cycles joined by a connector require at least six active sites; they cannot fit in four. Thus any inner selector and any exterior selector glue, and the inner selector exists by the six-site criterion.

### Seventeen faces: exact seven-shape compiler

Three omitted triples have exactly seven unlabeled shapes on six vertices. Now r_i=1+#omissions through i <=4. Apply the [same costed local relation bank](https://github.com/eliottcassidy2000/math/commit/5219494ddcd3d3f934a1cf3e669cb4cd9d6d6bf0), retaining exact C-cost Pareto dominance and B mark profiles. C-only components (<=4 pages) are universally extensible. If the saturated sites do not cover every omitted face, add a face avoiding them and apply the closed eighteen-face rung. On the remaining charts test the shared cross-assignment mask from valid internal-selector pins and independent projected exterior relations; universal common completions prune subtrees rigorously.

The native independent bitset verifier checked all seven omission shapes, with 3,747 viable B-mark patterns and 4,562 universal subtree certificates; 509 B patterns discarded directly by the non-saturated omitted-face criterion; 6,742 total mark-prefix visits. Maximum nine free cross bits. NO failed boundary relation tuple. These are exact integer computations, not random samples.

|omission mask (lex triples)|B patterns|universal subtrees|direct saturation skips|prefix nodes|
|---:|---:|---:|---:|---:|
|7|199|638|22|199|
|19|115|227|11|302|
|21|234|409|40|425|
|28|625|1076|74|844|
|1044|448|403|45|1076|
|1064|1063|971|92|1948|
|1537|1063|838|225|1948|

Replay by the existing [native bitset verifier](https://github.com/eliottcassidy2000/math/commit/a8834e62c9540a353841effb563a89ec1f7e05ad) with [exact local bank](https://github.com/eliottcassidy2000/math/commit/38610ae45b91555ade92aa22923f9e2ebb83462) or generate the bank by the associated JS relation compiler. Replace r.assign(6,0) by r.assign(6,1), and input the seven omission masks displayed above (each as a line); check their S6 orbits contain exactly all 1140 three-omission palettes. No other algorithm changes. The hypothesis for saturation pruning is now the analytic cap-eleven eighteen-face theorem, proved above; thus there is no circular appeal to the cap-ten result. The native output confirms all tested branches close.

The exact omission-set criterion is essential: adding a missing face reduces r by one at its three sites, and the previous rung is invoked only if all three have spare budget after the costed local reduction. This respects arbitrary exterior colors and all physical aliasings.
