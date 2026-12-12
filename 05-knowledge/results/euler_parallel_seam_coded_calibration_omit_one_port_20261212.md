# The coded parallel-seam calibration budget is within one base-field direction of optimal

The [neutral extension-field observer](hadamard_neutral_extension_observer_parallel_seam_20261212.md) encodes all m left port coordinates to recover their whole resolvent matrix. For recovering the seam pencil, **one coordinate can be omitted**: a single observer over extension degree m-1 suffices. More generally ceil((m-1)/e) coded observer vectors suffice with extension degree e. Conversely any fixed observer bank confined to the old ports whose combined base-field contact span has dimension at most m-3 admits two indistinguishable binary-style twin boards with different pencil. This leaves at most one direction open for arbitrary linear codes and is sharp for coordinate-supported coding.

We use char two, distinct terminals on each side, m>=3, ordinary old reads through pairs, and the neutral copied observer interface. Several observers may be read on either side. The lower bound concerns fixed base-field span of their contacts on the m port indices (lining up paired seam indices), not arbitrary appended interactions with the interiors or adaptive higher original reads.

## Omit one coordinate by decoding normalized rows

At a left observer with contact u, let d_z be the read observer diagonal. A calibration pair with original seam i gives the normalized mixed term k_i=(R_new[z,i])²/(d_z R[i,i]), where R is the old left resolvent. Instead of recovering R[i,i] first, multiply the mixed term by t²d_z to obtain
    (R u)_i²/R[i,i].
For a coded vector using distinct extension-basis weights on a subset J of left ports, the squared basis extracts every
    a_ij=R[i,j]²/R[i,i],    j in J.
When j is encoded its own row gives a_jj=R[j,j]. Hence for any pair with one encoded endpoint j the left normalized coupling is a_ij/a_jj, with no need to recover the unencoded diagonal. Encode all but one port (in groups of size e if necessary). Every pair has an encoded endpoint, and the original pair product gives the right factor by division. This preserves the whole old pencil reconstruction while reading one fewer independent coordinate. With one observer the number of extra activations is still m paired reads and one singleton read.

## An invisible two-dimensional contact plane below the budget

Let U be the combined base-field span of all coded observer columns, on both sides if used. Its orthogonal complement has dimension at least three by assumption. Pick any seam index j and two independent a,b in U-perp having coordinate j zero. The matrix D=ab^T+ba^T is nonzero alternating, annihilates all observer contacts, and has zero row j. Choose i,k with D_ik nonzero and let E be the single undirected edge ij of weight one.

For any alternating port matrix C, realize a module on twin vertices, with adjacency C tensor J_2 where J_2 is the two-by-two all-ones matrix, and mark the first vertex of each pair. The square of this adjacency is zero, so its detached determinant is t^(2m) and its marked resolvent is
    R_C=t^(-1) I + t^(-2) C.
Compare the assignments (C_L,C_R)=(0,D+E) and (D,E). Since D and E have disjoint nonzero edge positions, the singleton reads and original pair products agree. The change in either marked resolvent is t^(-2)D; it annihilates all coded contact vectors and has zero diagonal. Thus every observer singleton and old-seam/observer pair read agrees. Pair reads involving two observers also agree, because their cross products through the resolvent do not change.

But on the old seam triple {i,j,k}, the normalized three-by-three determinant of a single module is one plus t^(-2) times the sum of its squared contacts (no two disjoint internal edges fit). Splitting the two interactions across the two sides rather than putting both on one side introduces the nonzero cross product t^(-4)D_ik². Hence the full pencils differ. This argument works over any base field of characteristic two, and uses genuinely realizable twin boards, not just the dimensions of a formal matrix space.

If coordinate-supported observers omit two ports, one can take a and b directly on those two coordinates regardless of the dimension bound, and choose the third index for the other interaction. This yields the same physical obstruction and proves the coordinate-coverage threshold m-1 exact. General linear codes of dimension m-2 remain a separate case.

## Sharp arbitrary-code threshold when m>q+1

The one-direction gap closes for every m>q+1, in particular for all binary bundles with m>=4. Assume the observer span has dimension at most m-2, and take any two independent a,b in its annihilator. If D=ab^T+ba^T has a zero row, the preceding construction applies directly. Otherwise the projective directions of (a_i,b_i) have at most q+1 values, so two distinct nonzero rows i,j are proportional. They give D_ij=0. Choose k in a different direction: both D_ik and D_jk are nonzero. Ordinary twin diagonals would allow their contributions to cancel in binary. Here a private neutral decoration breaks that tie without affecting what the observers decode.

For each port use two twins and one private vertex, all with zero diagonal. Let u_i be the sum of its two twin coordinates. Choose the private vertex either isolated or joined to both twins. The block C_i then satisfies C_i u_i=0 and C_i³=0, so the marked diagonal is respectively g_i=t^(-1) or g_i=t^(-1)+t^(-3), but the marked entry of (tI-C_i)^(-1)u_i is always t^(-1). Also u_i^T(tI-C_i)^(-1)u_i=0. Assemble interactions by the matrix U C U^T, where U has the u_i as columns and C is the chosen alternating port-interaction matrix. Since the block resolvent R0 obeys U^T R0 U=0, the determinant does not change, and the resolvent correction is exactly R0 U C U^T R0. On ports the result is
    R_C=diag(g_i)+t^(-2) C.
The determinant of every detached module is still t^(3m).

Use the same decorations on both sides, choose g_i!=g_j, and place E on the absent edge ij. Compare (0,D+E) to (D,E) as before. All observer and old pair reads remain identical: diagonal values are unchanged, differences t^(-2)D annihilate all codes, and D,E have disjoint edge support. On the seam triple {i,j,k}, the old normalized mixed coefficient acquires the nonzero cross term
    [t^(-4)/(g_i g_j)] * [t^(-4)/g_k] *
           (D_ik²/g_i + D_jk²/g_j).
The parenthesis cannot vanish because the two g's are not proportional over F_q. Thus no code of rank m-2 can be sufficient in this range. Together with the omit-one construction, the exact rank threshold is **m-1** for m>q+1. At m<=q+1 a two-dimensional annihilator can occupy distinct nonzero projective directions, so this particular necessity proof does not cover it.
