# Every sixteen-face K6 block is removable at cap ELEVEN

23 Dec 2026. Continues the [cap-eleven 18/17-face theorem](https://github.com/eliottcassidy2000/math/commit/e63655be5b69427bae61eea1b23cfbad508b2a69), using the same exact [costed relation compiler](https://github.com/eliottcassidy2000/math/commit/5219494ddcd3d3f934a1cf3e669cb4cd9d6d6bf0). This is a restricted structural theorem for incidence eleven; no claim of unrestricted selector-colorability.

**Theorem.** In a minimal nonselector of maximum vertex incidence eleven, every six-site induced block with sixteen allowed faces is removable. Together with the prior 17/18-face closure, every such obstruction other than K6-minus-one has at most fifteen allowed faces on each six-set.

Use all 21 four-omission shapes from the [cap-ten 16-face proof](https://github.com/eliottcassidy2000/math/commit/ccf4c5fde10aa0865acf01b401fff4b19637500c). At cap eleven the residual budget is r_i=1+the omitted incidence at i, hence at most five. Any pure C-only component universally extends by the <=5-edge link lemma. Keep actual B mark degree profiles, costed C relations, and projected inside selector pins. No reduction assumes the same exterior mark can be independently recolored at two sites; only C-edge colors are made independent, which is a stronger extension test. If any omitted face avoids the saturated-site set, add it and appeal to the already proved cap-eleven 17-face atlas. Otherwise check all Pareto relation combinations via cross-bitset intersections. A common admissible assignment for every remaining local option closes the corresponding subtree.

The exact native replay of all 21 shapes (the final two highly symmetric shapes also use actual omission-preserving S6 automorphism canonicalization of sorted mark multisets) gives:
- 161,405 viable B patterns;
- 550,572 universal subtree certificates;
- 12,237 immediate saturation-cover skips;
- 522,900 prefix nodes;
- 199,418 noncanonical multiset skips in the two symmetry-pruned shapes;
- max 12 B-spoke bits;
- ZERO hostile full leaves.

[Complete 21-line output](https://github.com/eliottcassidy2000/math/commit/75dda0084b156e51dc087d8963780b01f87a5178), native file SHA-256 19e48da6b8d829f5500dadd62da96e48600b993cb9f680aa192dca1267dccfdf.

Replay the existing [native verifier](https://github.com/eliottcassidy2000/math/commit/a8834e62c9540a353841effb563a89ec1f7e05ad) and [indexed symmetry verifier](https://github.com/eliottcassidy2000/math/commit/c7f078cdc9cac0eaffbad0fc1a7542f7affbcb88) with the [local relation data](https://github.com/eliottcassidy2000/math/commit/38610ae45b91555ade92aa22923f9e2ebb83462), changing r.assign(6,0) to r.assign(6,1) and the representative input to these exact masks (same ordering as the prior 21-shape atlas):
    15,23,71,65543,131079,531,1043,2067,32787,163,291,4131,8227,16419,32803,524323,33283,66051,262659,786435,278657.
Use the full verifier for indices 0..18, symmetry-indexed for indices 19,20. This gives the reported totals. The previous-rung hypothesis for the saturation prune is the cap-eleven 17-face theorem, independently proved before running this calculation.

Delete all triples incident to the block, color the outside by minimality, then insert the computed compatible internal selector and marked cross spokes. Contradiction. This proves removability for arbitrarily large host palettes under the stated cap. The next cap-eleven rung has five omitted faces, residual up to six; disconnected internal-link removal will again be needed.
