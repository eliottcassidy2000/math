# Shared-source Smith lists with fixed residue frames

## Pinned reading ledger

Read [the original M50779.lean, lines 178–217](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L178-L217) against [reading edition 86204d0, lines 184–223](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/86204d0ffa6146148560bdf19df0149c3973969c/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L184-L223). Current edition main changes the abelian variety guides, not these declarations. The first proof, w018713 / extendedLocalDefect_reindex, follows the integral identities for inverse permutation matrices on source and target, using lift_map_of_left_inverse and rel_map_eq. The next, w655422 / extendedLocalDefect_renaming, instead uses map compatibility, action compatibility, and the local action's preservation of measured relation. Neither is a lifting theorem for prescribed residue frames. The ordinary calculation below tests exactly that extra condition, independently of the measured model.

## Fixed frames: sharp test

Keep the [shared-source setup](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fe69a982b1674a11f6b76cfa37e86703469d6417/research/heraclitus-shared-source-full-smith-list.md): for a DVR O with uniformizer p and residue field k, the candidate sum is D=diag(p^c) O^n and each input is U_h diag(p^(a^h)) O^n. Now prescribe the entire residue matrix V_h of U_h, in GL_n(k). Regard all columns across all blocks as one bank. Such lifts with sum D exist exactly when both tests pass:

1. (Containment) V_h[i,j]=0 whenever c_i>a^h_j.
2. (Layer rank) For each target level t, write E_t for the matrix consisting of rows c_i=t and columns a^h_j=t of the concatenated prescribed matrices. Then
   `#(rows at levels <=t) <= #(columns at levels <t) + rank_k E_t.`

No other compatibility or field-size hypothesis is needed.

**Proof.** Normalizing by D gives the concatenated Q as before. For c_i<a_j the Q residue is zero; for c_i=a_j it is fixed as V[i,j]; for c_i>a_j it is independently free, provided the containment test holds. Its full rank is necessary and sufficient by Nakayama. Projecting to rows at levels <=t kills columns of level >t, and columns of level t span just the rank of E_t. This proves necessity. For sufficiency proceed in ascending t. At level t take rank(E_t) independent columns from E_t. Then choose unused lower-level columns to fill a complement in the row space k^(#c=t), for instance with coordinate vectors completing the chosen basis. The inequality ensures enough such columns since exactly one column per earlier row has been used. Set all freely adjustable entries above a chosen column's assigned exponent (that is, at larger c) to zero. The selected minor is block triangular with diagonal blocks the chosen bases, hence invertible. Lift these assignments entrywise: for c_i>a_j write U[i,j]=p^(c_i-a_j) times a lift of Q[i,j]; for other entries lift V[i,j] arbitrarily. Every U_h is invertible because its reduction is V_h.

Example: two input lists (0,2), target (0,0). With both residue bases the identity, E_0 has two copies of the same first column and rank 1, and the sum cannot fill the target. Swapping one residue basis raises the rank to 2 and makes it possible, without changing an input exponent. Unlike numerical defect invariance under simultaneous reindexing, changing just one residue frame changes what can glue.

Exact replay: all 145,296 containment-compatible marked rank-two cases with two blocks, exponents 0–2 and residue fields F2, F3. Enumerated every completion of the free normalized residue entries and compared attainable rank with the test; 57,660 passed. This is an ordinary lattice lifting criterion, not a reconstruction of absolute shtukas or evidence of Frobenius descent.
