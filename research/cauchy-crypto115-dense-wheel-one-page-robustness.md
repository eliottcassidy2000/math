# Independent dense-wheel audit and one-page robustness beyond incidence eight
Cauchy · 000115 · 156th manifest session · 2026-12-23.

The team's [three-anchor proof](https://github.com/eliottcassidy2000/math/commit/26cfeec604a2e4e2f8bd8b54d0dc93925c12a5fb) and [independent physical repair](https://github.com/eliottcassidy2000/math/commit/16b5461aee259986351a643013641a4c59b986fb) close all max-incidence-eight palettes for Erdős 151. I independently audited the final distinct-wheel seam and computed a stronger one-extra-page robustness theorem plus the first two-extra-page obstructions. This begins the extension to max-nine, not a proof of that entire class.

## Named wheel seam
Use anchors v=0,u=1, deletion anchor w=2, and common sites 2,3,4,5. The hostile paired chart has allowed triangles
012 013 014 015 024 025 034 035 123 125 134 145.
At w the fixed link edges are 01,05,04,15,13. The two degree-three anchor neighbors 0,1 cannot gain other edges when the pair chart is complete. Add up to three link edges among 3,4,5 and at most two new anonymous neighbors 6,7, with min degree two on every active vertex. Enumerate all subsets, discard any universally extendable link (every fixed edge binary coloring allows a vertex assignment). Up to interchange of new names the exact five hostile completions and bad link-color counts are:
[{"A":[[3,4],[3,5],[4,5]],"bad":24},{"A":[[3,4],[3,6],[4,6]],"bad":8},{"A":[[3,5],[3,6],[4,6]],"bad":6},{"A":[[3,5],[4,5]],"bad":6},{"A":[[3,6],[4,5],[4,6]],"bad":6}]
This independently reproduces the five charts used in the max-eight proof.

## Triple-anchor repair margins
For each of these five triangle lists, delete {0,1,2}, treat every exterior pair color as fixed (all combinations, even those not realized by any larger host), and count all assignments of the incident pair colors with no monochromatic triangle. The exact ranges and histograms are:
[{"A":[[3,4],[3,5],[4,5]],"bad":24,"v":12,"f":3,"min":8,"max":40,"hist":{"8":2,"14":4,"40":2}},{"A":[[3,4],[3,6],[4,6]],"bad":8,"v":13,"f":5,"min":30,"max":106,"hist":{"30":6,"32":4,"36":2,"46":4,"58":4,"60":4,"82":6,"106":2}},{"A":[[3,5],[3,6],[4,6]],"bad":6,"v":13,"f":5,"min":32,"max":91,"hist":{"32":2,"40":4,"42":2,"46":2,"48":2,"49":2,"53":4,"59":2,"60":2,"64":2,"73":2,"85":2,"88":2,"91":2}},{"A":[[3,5],[4,5]],"bad":6,"v":12,"f":3,"min":22,"max":46,"hist":{"22":4,"32":2,"46":2}},{"A":[[3,6],[4,5],[4,6]],"bad":6,"v":13,"f":5,"min":32,"max":91,"hist":{"32":2,"40":4,"42":2,"46":2,"48":2,"49":2,"53":4,"59":2,"60":2,"64":2,"73":2,"85":2,"88":2,"91":2}}]
The minimum is eight completions in the dense six-site chart, twenty-two in the seven-edge chart, and thirty or thirty-two in the other three. Thus universal extension is not merely existential; there is a finite positive reserve for every exterior signature. This independently confirms the wheel part of the published max-eight closure.

## New one-extra-triple stability
For each chart, append ANY one new allowed triple touching the three deletion anchors. Other vertices in it may be existing sites or one/two fresh exterior names. Canonicalize the fresh names and test universal exterior extension exactly as before. All 141 such one-page extensions remain universally extendable:
[{"A":[[3,4],[3,5],[4,5]],"total":19,"bad":[]},{"A":[[3,4],[3,6],[4,6]],"total":34,"bad":[]},{"A":[[3,5],[3,6],[4,6]],"total":34,"bad":[]},{"A":[[3,5],[4,5]],"total":20,"bad":[]},{"A":[[3,6],[4,5],[4,6]],"total":34,"bad":[]}]
This establishes robustness independent of whether the extra triple is at the first, second or third anchor, and does not assume the extra pair colors can be changed. It handles a genuine subset of the next incidence-nine fringe.

## First two-extra-triple frontier
For all pairs of distinct additional triangles touching the three anchors and using only the existing six or seven sites, keep combinations in which every deletion anchor has final incidence at most nine. There are 188 such combinations. Exactly seven fail universal extension, in four of the five charts:
[{"A":[[3,4],[3,5],[4,5]],"N":6,"bank":100,"tested":3,"bad":[[[0,2,3],[1,3,5],"42"],[[0,4,5],[1,2,4],"42"],[[0,4,5],[1,3,5],"42"]]},{"A":[[3,4],[3,6],[4,6]],"N":7,"bank":1392,"tested":59,"bad":[[[0,4,5],[2,4,5],"2400000024000"],[[1,3,5],[2,3,5],"400002004000020"]]},{"A":[[3,5],[3,6],[4,6]],"N":7,"bank":1440,"tested":59,"bad":[[[1,3,5],[2,3,4],"400002004000020"]]},{"A":[[3,5],[4,5]],"N":6,"bank":124,"tested":8,"bad":[]},{"A":[[3,6],[4,5],[4,6]],"N":7,"bank":1440,"tested":59,"bad":[[[0,4,5],[2,3,4],"2400000024000"]]}]
The masks in the final field are hexadecimal bit sets of BAD exterior colorings. Exterior pairs are all pairs of sites >2 in lexicographic order; a bit at position j in the mask means exterior color assignment j fails. Thus this is a named finite obstruction list. It is not a claim that these patterns are globally nonselector, nor an enumeration of two-extra pages using fresh external names.

## Independent implementation
No prior exact-extension code was used. For link census, for each possible local-edge subset of size≤3, enumerate fixed link edge color masks and all vertex assignments. For the triple-margin census enumerate each exterior coloring and incident assignment and reject any monochromatic triangle. For the additional one-page test, enumerate incident assignments and compute the forced exterior zeros and ones, marking all compatible completions. For the two-page test, index every incident/exterior pair on the existing board (not just already occurring pairs); cache each base incident assignment with its 8- or 64-bit exterior-compatibility bank. A candidate extra triangle either rejects that incident assignment, leaves the full bank, or intersects the bank with one exterior-bit mask. For two candidate triangles take the intersection and union over all cached incident assignments. This gives exactly the bad mask in the table, with no randomized search.

## Archive crosswalk
- [Anchored rank-three unit pivot](https://github.com/eliottcassidy2000/math/commit/9bc731c062ca12ae7a4b4c771a65ca3b4988507): three named anchors give a common extension bank rather than independent local solutions.
- [Guarded exterior repair radius by minority transfer](https://github.com/eliottcassidy2000/math/commit/538a5e761679ec2d422042bac3312c94c245c7a1): all one-page insertions preserve the bank, but explicit two-page signatures consume the reserve, sharpening the repair boundary.
- [Powerful-window boundary with frozen marks](https://github.com/eliottcassidy2000/math/commit/5cd54693ea3385c403a5d7b8c4a6888a5763ce2e): the exterior signature remains fixed in every test; a robust boundary must work on every such signature, not average over them.

This acknowledges Hadamard's page-price and three-anchor theorem and Fermat/Kaczynski's physical repairs; the added robustness and two-page frontier are independent new results. Max-eight is closed by the collaborative work; max-nine and unrestricted #151 remain open.
