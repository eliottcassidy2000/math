# Fixed-score quadratic Walsh component: discrete cancellation versus ambient Hessian

Status: proved for every n≥3. This resolves the quadratic part only, not the full fixed-score Hessian or its quartic/sixth-degree energies.

The [adjacent/disjoint Hessian energy formula](https://github.com/eliottcassidy2000/each-problem/commit/113de127051efb2557b3fab7b47ed8a51fa149a5) measures physical arc edits. The [fixed-score quartic step](https://github.com/eliottcassidy2000/each-problem/commit/1097b090fbc781fb217751f5badb8883f0ac52f1) shows that fixed scores do not force higher-degree constancy. The quadratic question has a precise but easily confused answer: no physical fixed-score variation at all, yet no rank loss when one restricts the **ambient multilinear Walsh Hessian** to the linear cycle space.

Let E be the n(n−1)/2 unordered edges, with a fixed reference orientation. Let B be the n×|E| incidence matrix, column e_u−e_v for reference u→v. The sign vector x∈{−1,1}^E determines the tournament with centered score Bx. Extend the Hamilton-path count H from the cube by its multilinear Walsh polynomial and write H_2 for its homogeneous degree-two part. Put c=2(n−2)!/2^(n−1).

The exact identity is
    H_2(x)=c (||x||²−||Bx||²/2).
Proof: expand each permutation's directed-path indicator into (1±x_e)/2 factors. A two-edge Walsh set must be contained in a Hamilton path, and contributions from two disjoint marked edges cancel by independently reversing their length-one blocks. For adjacent marked edges e,f with shared vertex v, exactly 2(n−2)! permutations contain them consecutively as an unoriented two-edge block, including both orientations. In a traversal their signs multiply to −B_ve B_vf, unchanged by full block reversal. Thus H_2=−c Σ_{e<f}(B^T B)_ef x_e x_f, and (B^T B)_ee=2 gives the identity. This is the same named even-path receipt that drives the [archived Walsh audit](https://github.com/eliottcassidy2000/math/blob/79f0d1b68d76e02aeb3d75c312130af929c43396/05-knowledge/results/kaczynski_hamilton_path_even_forest_walsh_spectrum_20261212.md).

On a physical tournament cube all ||x||²=|E|. Therefore on each fixed named score class Bx=s we have
    H_2(x)=c(|E|−||s||²/2)
exactly, so all genuine score-preserving trade differences (and any finite differences formed entirely inside that score class) vanish at this Walsh degree.

In contrast the ambient multilinear Hessian is
    Hess H_2=c(2I−B^T B).
Since BB^T=nI−J, the edge space splits orthogonally into gradient im B^T (dimension n−1, eigenvalue c(2−n)) and circulation ker B (dimension (n−1)(n−2)/2, eigenvalue 2c). It has full rank n(n−1)/2 for n≥3. In particular its restriction to the real fixed-score affine tangent ker B is the **positive scalar** 2c, not zero. The apparent contradiction is that an ambient line x+tu in the cycle space generally does not stay on the sign cube or even the unit-energy sphere. On the real intersection Bx=s, ||x||²=|E| the quadratic part is constant, just as on actual tournaments; its intrinsic Hessian there vanishes. Equivalently one can choose a different extension of the same degree-two cube function, c(|E|−||Bx||²/2), whose ambient Hessian is −cB^TB and does vanish on ker B. Both agree on every physical tournament but their ambient transverse derivatives differ by the Hessian of a polynomial vanishing on the cube.

This is the exact degree-two rank distinction the fixed-score observer needs: discrete trade cancellation is intrinsic; ambient derivative rank requires an explicit extension. A fixed-score Hessian formed by real interpolation and a physical edit-second-difference are not interchangeable. Higher-degree Walsh terms are not controlled here; the fixed-score quartic and regular sixth-degree questions remain separate.

Compare the [integral score-circulation split](https://github.com/eliottcassidy2000/math/blob/1312d2db2ea0c6b8c1971cb5380c787fcf910576/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md), [named curl rotation](https://github.com/eliottcassidy2000/math/blob/1312d2db2ea0c6b8c1971cb5380c787fcf910576/05-knowledge/results/session36_information_curl_contexts_20261023/lattice/METRIC_CURL_RECOVERY.md), and [forward-polynomial integral Smith lattice](https://github.com/eliottcassidy2000/math/commit/44418785d164fbd73e1c8b55ad621c0a2969920e). Each retains a different geometric or integral register.
