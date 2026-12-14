# The fourth polar deletion costs nine or ten seeds, depending on geometry

On the 81-vertex Brouwer–Haemers graph over F₃, delete all affine lines in exactly four of its ten isotropic directions. The minimum seed count for triangle peeling of the remaining graph is **10 when the four removed projective directions are coplanar and 9 otherwise**. This is an exact computer-assisted classification of every one of the 210 possible deletion sets. It is a one-factor result; mixed tensors containing both four-deletion types require a separate welding certificate.

| Rank of the four removed directions in F₃⁴ | Count of deletion sets | Binary kernel dimension | Ternary kernel dimension | Minimum seeds |
|--:|--:|--:|--:|--:|
| 3 (coplanar) | 30 | 10 | 10 | 10 |
| 4 (spanning) | 180 | 8 | 9 | 9 |

The coplanar class consists of nontangent sections of the elliptic quadric. This explains the new binary defect geometrically. A Fourier character lies in the affine-line incidence kernel (over a splitting field of characteristic other than 3) exactly when its linear form vanishes in no retained direction. Each deleted point contributes its two nonzero tangent characters. A deleted set of four points contributes two more if and only if it is the entire section of a nontangent plane. In that case the four points span their plane and there is only one additional section; any line of the quadric contains at most two points. The binary kernel therefore gains two dimensions relative to the spanning case. The ternary ranks in the table are direct modular eliminations.

The [deterministic replay](replay_hardy_polar_four_deleted_directions_exact_peeling_20261214.js) constructs the isotropic triangle incidence for every set, verifies both kernel dimensions, and checks a stored explicit seed set of the corresponding lower-bound size by queue peeling. No search is needed to verify the 210 upper bounds. A peeling seed set has to determine all kernel words over each coefficient field, so the larger of the two kernel dimensions is an unconditional lower bound for any peeling schedule.

At up to three deletions one cannot remove a nontangent section, which is why the [prior tensor law](https://github.com/eliottcassidy2000/math/blob/2cb6244c97c2031ce37b2a6fef240372d8d0de4a/research/hardy_polar_tensor_deleted_directions_exact_peeling_20261214.md) can use only the number of deleted directions. This fourth-direction split identifies exactly where that description fails. It is not a conclusion about the unrestricted Erdős #600 extremal problem.
