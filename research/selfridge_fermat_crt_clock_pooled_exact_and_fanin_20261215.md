# Exact pooled and systematic fan-in budgets for the CRT clock

With trusted marginals, [the named-read theorem](https://github.com/eliottcassidy2000/math/blob/d29e6e472be40a87aec3c9327f268e5741fde793/research/selfridge_fermat_crt_clock_exact_fault_budgets_20261215.md) gives four K_(9,16) phase blocks. In each, measure the 120 edges off a spanning tree; these freely determine the remaining edges by leaf peeling with the trusted marginals. Thus the fiber has 480 free binary data coordinates. Allow each returned frame to XOR selected phase cells, and put the faults on returned frames, not the raw cells or the trusted marginals.

| Demand | Direct | Block-local XOR | Unrestricted XOR |
|---|---:|---:|---:|
| No fault | 480 | 480 | 480 |
| One erasure | 484 | 484 | 481 |
| One error or two erasures | 572 | 508 | 489 |
| One error plus one erasure, or three erasures | 576 | 512 | 490 |

Proof: a fiber of size 2^k requires k noiseless bits, or k+1 by puncturing for one erasure, and a total parity attains the latter. Minimum distance three is necessary and sufficient for one error or two erasures. Disjoint radius-one balls require 2^(n-k)>=n+1. For k=480 the smallest n is 489; use a 9-row matrix of distinct nonzero check columns, including an identity on the nine parity positions, with 480 other columns. For k=120, n=127 is minimum and the seven-row matrix uses every nonzero column. A distance-four code punctures to a distance-three code and gets the matching upper bound by adding total parity. For block-local, hold the other blocks fixed and place all faults in this block; this forces the stand-alone minimum four times. To implement the codes, read XORs of the named free data cells. None of this claims error correction for raw phase cells reused across reads.

## Optimal systematic fan-in: 237

Keep the same 480 data cells as singleton frames and restrict each of the nine new frames to XORs of those 480 cells. The check columns for data must be distinct and neither zero nor unit (the latter already belongs to a parity frame). There are 502 choices, hitting each of nine rows 255 times. To minimize retained incidence after dropping 22 columns, remove the all-ones column, all nine weight-eight columns, and twelve weight-seven columns. Their total weight is 165, so at least 2295−165=2130 incidences remain and some row has at least 237. For equality choose as the missing pairs of the twelve weight-seven columns the edges of the 9-cycle plus the disjoint chords (0,3),(1,4),(2,5). A row is hit 234 plus its graph degree, at most 237. This is a fan-in bound in the fixed systematic operands, not a lower bound on taps when omitted cells may also be used.

Archive mechanisms: [graphic Pascal seams](https://github.com/eliottcassidy2000/abstract-structures/commit/db632d03e3ac8bb117218dae5e26a9612adbe1c1) separate physical cuts from other codes; [component gauges](https://github.com/eliottcassidy2000/abstract-structures/commit/34ac486faf2a5e966854c522b1c79e1f328dc907) separate raw and returned faults; [two-quota prime-field guards](https://github.com/eliottcassidy2000/abstract-structures/commit/228aa4e59b6484a5715b12dc7af52c67379f5c18) suggest splitting anchor and repair roles. This is a finite coding result, without arithmetic assumptions on the phase labels.
