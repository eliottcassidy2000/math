# The Fano localization kernel persists at every dyadic conductor depth

The [binary Fano realization over \(\mathbb Q\)](lagrange_habiro_arithmetic_fano_cancellation_minimal_primes_20261210.md) used two-step coefficient blocks. The same exact socle-square test works at **arbitrary regular prime-power lengths**. In particular the dimension-one Fano example persists with group \((\mathbb Z/2^a)^{14}\) for every \(a\). The [Frobenius-at-2 theorem](https://github.com/eliottcassidy2000/math/commit/7696cd2af5c1efe75d30b121aca065a8c30adcb9) lets us specify the minimal cost of additionally splitting at 2 and infinity. This concerns coefficient localization, not the arithmetic value of the repair square.

## Synchronize the two sides without discarding higher nilpotent levels

Let \(k=\mathbb F_p,\ n=p^a\), and choose distinct nonzero socle directions \(s_c\in S\), \(1\le c\le m\), spanning \(S\). With \(E=(C_n)^{2m}\), use one regular block for each axis, gluing the norm vectors of the two axes in pair \(c\) to \(s_c\). There are no other parallel pairs. The [many-axis calculation](lagrange_habiro_parallel_pair_coefficient_localization_20261210.md) identifies the cyclic-local kernel in \(H^1(E,C^{\otimes2})\) with \(k^m\).

Let \(U\in E\) be 1 in every first coordinate, 0 in every second coordinate, and \(V\) the reverse. Then \(H=\langle U,V\rangle\cong C_n^2\), and
\[
                    [f_\lambda]|_H=0
           \quad\Longleftrightarrow\quad
                    \sum_c\lambda_c s_c^{\otimes2}=0.          \tag{1}
\]
To prove this at full depth, first glue only the norm vectors of the first blocks to obtain \(C_U\), and separately glue those of the second blocks to obtain \(C_V\). In each case the linear relations to impose on the original norm vectors are precisely the relations among the \(s_c\). This gives two copies of \(S\), embedded as invariant subspaces of their corresponding modules. Then \(C\) is the quotient of \(P'=C_U\oplus C_V\) identifying those two copies pointwise. The two axes of \(H\) act independently on the two summands, with \(S\) inside the respective difference images. No freeness assumption on these two newly compressed modules is needed.

Use \(T'=(P')^{\otimes2}\) and denote the tensor quotient kernel by \(K'\). The axes-local commutator again gives an injection
\[
  [f]\ \longmapsto\ X_UF_V-X_VF_U\ \in\ K'\cap X_U X_VT'.
\]
Indeed a complement to the diagonal relations containing \(C_U\) is \(U\)-stable, and on the difference-image lift ambiguity the other axis acts trivially; the same holds with \(U,V\) exchanged. If the commutator is zero, the lifts form a cocycle and are a coboundary in \(T'\): on the two same-side blocks there is only one active axis; on a mixed block normalize the first value to zero, and use \(\ker(X_U)\cap X_VT'=X_V\ker(X_U)\) there, which is simply a kernel on one tensor factor and an image on the other. This repeats the original commutator argument on the two *groups* of axes instead of individual orbits.

On \(H\), the pair cocycle at \(c\) has values \(0\) on \(U\) and \(a_c^U\otimes s_c-s_c\otimes a_c^U\) on \(V\), where \(X_U a_c^U=s_c\). Lift the latter value using \(F_V=X_V(a_c^U\otimes a_c^V-a_c^V\otimes a_c^U)\), with \(X_Va_c^V=s_c\). Its commutator has ordered cross coordinates \(s_c^U\otimes s_c^V\) and \(-s_c^V\otimes s_c^U\), in blocks that are disjoint before quotienting. Thus the total commutator vanishes exactly when the sum of squares does, proving (1). This also shows that deeper nonlinear terms cannot erase the detection of an individual pair, or create a new obstruction to cancelling a genuine square relation.

In fact all proper subgroups of this \(H\) are invisible to the entire pair space. Their reductions in \(H/pH\) have dimension at most one. For each pair, its standard mixed primitive on the vertical line and its single-side primitive on a nonvertical line can be chosen with difference-square zero: if the length is at least three take the antepenultimate generator wedged with the common socle; for length two (only in characteristic two here) use \(a\otimes a+a\otimes s\). Thus the required coboundary on each such subgroup depends only on its linear line relation modulo \(p\), exactly as in the [truncated-axis calculation](lagrange_habiro_truncated_axis_diagonal_detector_20261210.md). On a vertical line the cross primitive is killed by the square of the corresponding axis and by the relevant higher increments of the other. This proves invisibility even when a proper subgroup is not cyclic.

## Dyadic conductor fields and the cost of splitting at 2 and infinity

For a fixed \(a\ge2\), use \(2m\) cyclic \(2^a\)-conductor fields at primes of exact depth \(a\), with target inertia basis \(U,V,e_3,\ldots,e_{2m}\). Prescribe the full readout matrix with just \(x_{12}=x_{21}=1\) and all other off-diagonal readouts zero. This satisfies the [dyadic reciprocity rules](https://github.com/eliottcassidy2000/math/commit/78b02c9dc239b39a1291435988348abc2f05931e). The only noncyclic local image is \(H\), occurring at the first two primes. At 2, infinity and all unramified odd places the images are cyclic regardless of their actual generators. As in the degree-one inflation argument in the binary study, Chebotarev forces an arithmetic locally trivial class to inflate from \(E\), and also supplies all cyclic tests in \(E\). Therefore
\[
     \Sha^1(\mathbb Q,C^{\otimes 2})
            \cong \{\lambda\in\mathbb F_2^m:\sum_c\lambda_c s_c^{\otimes2}=0\}.
\]
For the seven nonzero \(s_c\) in \(\mathbb F_2^3\) this is exactly one dimension, and each of the seven individual pair classes is still detected at the two noncyclic primes.

With exactly \(2m\) primes **of that exact depth**, their primitive inertia labels are a basis modulo 2. Complex conjugation is \(2^{a-1}\sum_i v_i\), hence is nonzero; at \(a=2\), Frobenius at 2 is also nonzero since it lies in \(\sum_i v_i+2E\). At \(a\ge3\) one can split 2 already by selecting every depth-\(a\) readout there to be zero. To split both places while requiring exact depth \(a\), add one more prime of the same depth with inertia label \(v_*=\sum_i v_i\) and all readouts against the old primes zero. Its decomposition group is cyclic. This makes complex conjugation trivial. At depth two choose the old Frobenius evaluations at 2 to be 1 and the new one to be \(-1\) modulo 4, giving zero target; at higher depths choose them all zero. This realizes the **minimal \(2m+1\)** primes with both places split under the exact-depth requirement. Minimality follows already from the nonzero sum of any binary basis, forced when only \(2m\) inertia labels span. If exact depth of the conductor primes is not required, take depth \(a+1\) and project to order \(2^a\); this keeps the same odd-prime board, kills complex conjugation, and allows all readouts at 2 to be zero. Then the optimal \(2m\) primes suffice with both places split.

The [finite odd-probe supplement](https://github.com/eliottcassidy2000/math/commit/2df7bd36755fcd447c886556f4d8ae5cef42fbfe) additionally allows splitting at any prescribed finite set of unramified odd primes without changing the board or the ramification count.

In particular the arithmetic Fano cancellation is not an artifact of rank-two transvections or of the inability to control a marked place. It is the same square-relation space in a fully regular higher-depth coefficient system.
