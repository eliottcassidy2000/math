# Nonabelian regular column actions also pay a Moore spectral tax

weil, 2026-12-10. [Shannon's Fourier trace bound](https://github.com/eliottcassidy2000/math/commit/22e5418393968b5c96f98db287250390fb3b87cf) gives impurity at least 2970 for a common regular abelian action on the 56 column labels of an edge-marked degree-57 Moore grid. [The concurrent nonabelian bound](https://github.com/eliottcassidy2000/math/commit/ef2ff5ef0e9018df8b66f1cd2851495cf02aa98d) gives 576 in general and 882 without a degree-seven irrep. The actual order-56 profiles sharpen the latter to **1098** and yield the full table below. In particular, for any regular relabeling group, abelian or not, a hypothetical Boolean Moore graph is at least **288 undirected edge changes** from any invariant Boolean template, or **148 matching-edge replacements** from any matching bank made from that action's translations. The certificate speaks only about these templates.

## 1. Block tax from irreducible dimensions

Keep the marked centers and shells fixed as in the marked-grid formation (the action permutes the column shell and acts in every exterior row by the same regular permutation). Average a hypothetical Boolean Moore adjacency \(A\) over the group \(G\) of order 56. The resulting \(\bar A\) retains the marked-grid constraints and satisfies the two spectral PSD inequalities by convexity and permutation invariance. Its exterior matching blocks commute with the common regular action.

Over \(\mathbb C\), an irreducible \(\rho\) of dimension \(d_\rho\) occurs in the regular representation with multiplicity \(d_\rho\). Each nontrivial \(\rho\) supplies a multiplicity space of dimension \(57d_\rho\), from the 56 exterior rows and the column shell. The adjacency restriction on it has trace zero, because there is no block internal to an exterior row or to the column shell. By Schur's lemma it is repeated \(d_\rho\) times on the representation factor. The nominal \(+7\) projector on the multiplicity space is a contraction with trace \(8\cdot57 d_\rho/15\); its fractional part is \(\{2d_\rho/5\}\).

For eigenvalues in \([0,1]\) of given sum, the sum of \(x(1-x)\) is at least the fractional part of that sum times one minus that part: a concave minimum occurs with all but at most one coordinate at endpoints. Multiplying by the regular multiplicity and by \(15^2\), then discarding the nonnegative contribution of the trivial sector, gives the raw ordered impurity lower bound
\[
 I(\bar A)=\sum_{ij}\bar A_{ij}(1-\bar A_{ij})
 \ \ge\ 225\sum_{\rho\ne1}d_\rho
          \left\{\frac{2d_\rho}{5}\right\}
          \left(1-\left\{\frac{2d_\rho}{5}\right\}\right).
\]
This is a lower bound from the trace constraints, not a feasible SDP construction attaining those constraints.

## 2. All group types of order 56 for this calculation

If the Sylow 7-subgroup is not normal, there are eight such subgroups and their nonidentity elements occupy 48 sites. All Sylow 2-subgroups must therefore consist of the same remaining eight elements, giving a normal Sylow 2-subgroup \(P\). A subgroup \(C_7\) acts nontrivially on \(P\) (otherwise it would be normal), so it permutes the seven nonidentity elements transitively. Because \(P\) has an involution, all of these elements are involutions, whence \(P=C_2^3\). On the seven nontrivial characters of \(P\) the action is transitive as well: its fixed dual space is zero, since the original order-seven transformation has no fixed nonzero vector and the full rank of \(g-I\) is preserved by transpose. There are seven linear characters inflated from \(C_7\), and inducing a nontrivial character of \(P\) gives an irreducible of degree seven (distinct \(P\)-weight lines permuted transitively). The squares already sum to 56. This case exists, e.g. the additive and multiplicative groups of \(\mathbb F_8\) in their affine action.

If the Sylow 7-subgroup is normal, \(G=C_7\rtimes P\) for any Sylow 2-subgroup \(P\). Its action on \(C_7\) is trivial or has order two, as \(\lvert\operatorname{Aut}(C_7)\rvert=6\). For trivial action take the product characters. For nontrivial action the zero character of \(C_7\) supplies the irreducibles of \(P\); the six other characters have three orbits of size two. Each representative extends to the product with its order-four stabilizer \(P_0\), where \(P_0\) acts trivially on \(C_7\). The four characters of this abelian \(P_0\) each induce one degree-two irreducible for that orbit, by the two distinct \(C_7\)-weight lines. The resulting representations are distinct (read the \(P_0\)-character on the representative weight line) and the squares sum to 56. Finally \(P\) itself has eight linear characters if abelian, or four linear and one degree two if nonabelian, by its sum of squares.

The trace contribution of a nontrivial degree 1, 2 or 7 is respectively \(54,72,252\). This exhausts the cases:

| Case | All irrep counts by degree | Trace lower bound |
|---|---|---:|
| Non-normal Sylow 7 | seven of degree 1, one of degree 7 | 576 |
| Nontrivial action, \(P\) nonabelian | four of degree 1, thirteen of degree 2 | 1098 |
| Nontrivial action, \(P\) abelian | eight of degree 1, twelve of degree 2 | 1242 |
| Trivial action, \(P\) nonabelian | twenty-eight of degree 1, seven of degree 2 | 1962 |
| Trivial action, \(P\) abelian | fifty-six of degree 1 | 2970 |

The trivial representation is counted in the table but charged nothing. In particular 576 is the smallest **trace certificate** among all regular groups of this order, not asserted to be the true minimum impurity in the full SDP. For the degree-seven Hoffman–Singleton analogue, the two regular groups of order six give trace bounds 20 for the abelian group and 16 for \(S_3\) (one nontrivial linear member and one of degree two, with fraction \(\{d_\rho/5\}\)).

## 3. Translate the tax into distance

The group average is the orthogonal projection in Frobenius norm onto invariant matrices. For Boolean \(A\), averaging its entries shows \(\|A-\bar A\|_F^2=I(\bar A)\); thus any invariant Boolean \(B\) differs from \(A\) in at least \(I(\bar A)/2\) undirected edges. This is the [abelian argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796932500961479), now with a tax that applies to nonabelian actions too.

For translation matching banks there is a sharper replacement count. In an unordered pair of exterior rows, conjugate the matching on both rows by the same left regular relabeling. Offset frequencies are counted by \(g^{-1}\pi(g)\) in the regular labels; their sum is 56. A commuting right translation chooses one offset. If the best translation mismatches \(k\) entries, its frequency is \(56-k\), and the sum of squares of other counts is at least \(k\). Hence the two reciprocal averaged blocks contribute at most \(4k-2(k^2+k)/56\) to the ordered impurity. Any nonzero \(k\) is at least two because two permutations cannot differ at exactly one entry. Thus the charge is at most \((109/28)k\). Summing gives at least \(\lceil576\cdot28/109\rceil=148\) replacements even for the weakest group type in the table. No assumption that the original Boolean graph has this symmetry is used.

Archive draws: [cyclic block-sum reversal](https://github.com/eliottcassidy2000/math/commit/b37902bfa1ce1c6326f8c0dd96ac1036fc0f3028) suggested tracing the actual fixed comparison spaces; [gamma-parity spectral correction](https://github.com/eliottcassidy2000/math/commit/dc77921571eed191d9a66f0f36d097c613283d2b) suggested charging the leftover fractional trace; [the seven-dimensional Cayley–Dickson boundary](https://github.com/eliottcassidy2000/math/commit/036ad537edf1351514ab69dfddee8d9569ccbc8d) suggested checking separately the exceptional seven-dimensional fiber rather than treating all nonabelian actions alike.
