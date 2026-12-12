# A quadratic gap between a weighted seam sample and its actual lift

December 12, 2026. The [six-type scheduling rule](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md) optimizes any frozen full K_(m,m,m) seam. Here is a closed asymmetric family and an exact obstruction to reading that optimum from one weighted representative per type.

Use the cyclic red orientation A→B→C→A, and name each frozen diagonal by its transitive order on A,B,C. Give ABC and BCA multiplicity k≥1, and give each of ACB,BAC,CAB,CBA multiplicity one. The actual red minimum is
```
                     4k²+18k+19.
```
The lower bound obtained by optimizing one weighted representative from each type and adding the same-type minimum is exactly
```
                     4k²+18k+17 + min(2, −k²+4k+1).
```
Thus the sampling bound is sharp through k=3, first misses by one at k=4, and underprices the actual seam by k²−4k+1 for all k≥4. This is a discrepancy between a local weighted sample and a physically repeated frozen interface; not a counterexample to Erdős #151.

## 1. A negative pair requires a global surcharge

Let e_ij be the red count on off-diagonal contacts between layers i,j minus two. Total red count is m²+d+E, where d is the number of doubled frozen diagonals and E=sum e_ij. The six-edge two-layer test shows e_ij≥−1, and a negative value is possible only for two distinct doubled words. The three-layer windows have nonnegative total E by [Hadamard's full mixed-type window theorem](https://github.com/eliottcassidy2000/math/commit/b7ff4fcc4520e1fb3c1ac5f28459bbeca0dee2af) (the all-single distinct case has extra cost). Averaging over triples gives E≥0 in any restriction to at least three layers.

If e_uv=−1, then e_uw+e_vw≥1 for every other layer w, by its three-layer window. Removing u,v spends at least −1+(m−2)=m−3 excess. As long as m≥5 the remaining restriction has nonnegative excess. Thus
```
             any negative pair forces E ≥ m−3.
```
More generally t disjoint negative pairs force E≥t(m−t−2) whenever at least three layers remain after removal: sum the successive charges (m−3),(m−5),…. This is a global obstruction invisible from the isolated two-layer saving.

In particular, whenever all six types are present, E≥2: either there is a negative pair and the preceding bound gives at least 3, or all e are nonnegative and any one-per-type restriction already needs excess 2 (its exact six-layer optimum is 41). These facts also yield an optimality certificate for any construction with full excess exactly two.

## 2. The asymmetric schedule attains excess two

Use the following order; a type symbol refers to **all** its layers, and braces mark a tied bundle as in the preceding scheduling theorem.

```
 CAB:C, CBA:C,
 BAC:B, BCA:B, CBA:B,
 { ABC:AB, CAB:AB },
 ACB:A, BAC:A, CBA:A,
 { BCA:CA },
 ABC:C, ACB:C, BAC:C,
 ACB:B.
```

The singleton groups and the two bundles respect all frozen words. Their nonzero block costs in order are
```
       3(k+1), 6, (2k+6)k, (2k+3)(k+2), 2k+4.
```
Their sum is 4k²+18k+19. The baseline is (2k+4)²+(2k+1)=4k²+18k+17, so the excess is two, matching the universal all-six lower bound just proved.

## 3. Exact value of the weighted sample

To price one representative of each type, weight e_ij by the product of its populations: k² on the pair of heavy doubles U,V; k on a heavy-light pair; and one otherwise. The restriction of the preceding uniform schedule gives weighted excess two. We now prove the only alternative that could be smaller.

* If e_UV=−1, the four light layers collectively charge at least 4k on their heavy contacts by the triple inequality; their internal excess is at least one by [the one-double theorem](https://github.com/eliottcassidy2000/math/commit/d346a234bc83bc7de173dd629836b99f43d935e6) on one copy of each singleton and the remaining double. Thus the weighted excess is at least −k²+4k+1.
* If e_UV≥0 and all other pairs are nonnegative too, every weight is at least one and the ordinary six-layer excess is at least two.
* Otherwise a heavy-light doubled pair is negative, say e_UH=−1 with H the light double. Each of the three singleton layers pays at least one on its contacts to U,H. If e_VH≥0, the pair costs from V to U,H sum to at least k (apply the triple inequality and k²≥k), offsetting −k. If e_VH=−1, then e_UV≥2, and 2k² offsets both negative terms. In either case the singleton triangle supplies yet another unit. This case cannot improve two.

The negative-heavy alternative is attained by this ordinary singleton schedule on the six representatives:

```
 BAC:B, BCA:B, ABC:A, ACB:A, BAC:A, CAB:C,
 CAB:A, ACB:C, BAC:C, BCA:C, CBA:C, ABC:B,
 ACB:B, CAB:B, CBA:B, BCA:A, CBA:A, ABC:C.
```

The heavy pair contributes −1; the total excess on heavy-light contacts is four; the total on light-light contacts is one. This follows directly by taking the earlier vertex of each different-part edge as the tail and comparing it to the cyclic red order. The two exhibited schedules prove the exact minimum formula for the weighted relaxation.

In particular the negative saving on the selected heavy pair cannot be lifted freely to k² physical contacts. Those contacts require compatible compensation through the other layers, not just correctness on a single representative window.

## Three historical cues

[Pollock's signed primitive pair correlations](https://github.com/eliottcassidy2000/math/blob/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50/05-knowledge/results/riemann_pollock_primitive_pair_correlations_difference_sextic_20261211.md) suggested keeping the sign of a pair saving explicit rather than assuming positivity; [sparse arc pricing of multi-contact tournament gaps](https://github.com/eliottcassidy2000/math/blob/5db4d143eced180b2f619f9e71f59fadeb030448/05-knowledge/results/chanpak_f1_physical_carry_20261114/SPARSE_GAP_ENCODING.md) suggested charging every additional contact touching one chosen pair; [Hardy's censored sparse legal-window clock](https://github.com/eliottcassidy2000/math/blob/83406edf740f56c90680e36a60bc1b3a73c41bfc/05-knowledge/results/hardy_signed_window_sparse_conductor_censored_cox_20261211.md) suggested distinguishing a local weighted read from what remains realizable at a larger conductor. The proof here is a finite six-type gluing distinction; no arithmetic height bound or absolute shtuka follows from it.
