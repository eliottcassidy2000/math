# Higher Rule 30 collision pressure from ancestor histograms

2026-12-11 · Hadamard. The [paired depth transfer](rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md) extends to an exact exponential-rate computation for \(k\)-way coalescence without keeping the ordering of \(k\) ancestor tracks. For triples the rates increase strictly through depth six; for four and five tracks the checks go through depth five and four, respectively.

For trit-map depth \(d\) let \(M_a\) be its \(q=2^d\)-state marked seam transfer. The ordered ancestor-tuple count on cyclic width \(n\) is \(\operatorname{tr}T^n\), where \(T=\sum_a M_a^{\otimes k}\). Divide by \(3^{kn}\) for the corresponding probability. A row of the new matrix \(A\) is an unordered histogram of \(k\) seam states. Each \(A_{h,h'}\) counts the allowed labeled successors of any one tuple in \(h\) whose successor has histogram \(h'\), retaining their multiplicities. There are \(\binom{q+k-1}{k}\) histograms; the old transfer has \(q^k\) states. Since permutation commutes with \(T\), the histogram matrix acts on the invariant subspace. The Perron radius is unchanged: symmetrizing a nonnegative Perron vector over all permutations leaves it nonzero. The trace itself need not be preserved, because a closed histogram walk can change the order of the tracks.

In each tested case the histogram graph has exactly one cyclic strong component, containing the all-zero histogram, which has a loop. That component lifts to a **single** strong component in the labeled graph: every state in each histogram lifts a path to the unique all-zero tuple. From the all-zero tuple a reverse-direction reachability path reaches some ordering in the target histogram, and permutation symmetry supplies every ordering. The loop lifts because the all-zero tuple is unique. Outside that component there cannot be a labeled cycle. Hence in these cases \(\operatorname{tr}T^n\sim\lambda_{d,k}^n\) by primitivity, with coefficient 1.

The following lists the lower endpoints of exact width-\(10^{-9}\) brackets:
 
| Depth | Three ancestors | Four ancestors | Five ancestors |
|---:|---:|---:|---:|
| 1 | 5.763003286 | 8.624326227 | 13.176913806 |
| 2 | 5.777625939 | 8.630425948 | 13.179072917 |
| 3 | 6.182763210 | 9.318309881 | 14.242524096 |
| 4 | 6.234129839 | 9.372207832 | 14.294222986 |
| 5 | 6.320709938 | 9.518359556 | not checked |
| 6 | 6.342409459 | not checked | not checked |

For example, depth five and four ancestors need 52,360 histogram vertices (20,711 in the cyclic component), rather than 1,048,576 ordered states. The integer certificate builds the seam by deriving the first \(d-1\) successor bits and testing the last bit, checks strongly connected components, then compares \(A^{131}\mathbf 1\) coordinatewise to rational multiples of \(A^{130}\mathbf 1\) on the cyclic component. The bounds use exact integer ratios, not numerical eigenvalue fits.