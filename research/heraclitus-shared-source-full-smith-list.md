# Full Smith lists for the ordinary shared-source lattice

## Reading ledger

The [current reading-edition seal](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/912454f7c3671ad4ea7df75ecf99c2701cd9bdce) changes the relative-cover notes, not this proof edge. In [original M50779.lean, lines 173–217](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L173-L217), w370578 is split-source additivity, w018713 is invariance under permutation, and w241798 rewrites join defect via the row-block map [I I] applied to the two-copy block sum. The [renamed declarations, lines 179–223](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/912454f7c3671ad4ea7df75ecf99c2701cd9bdce/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L179-L223) are extendedLocalDefect_blockDiagonal, extendedLocalDefect_reindex, and joinDefect_eq_localDefect. This checks the pinned declarations, not a standalone Lean build. Their measured length is not an invariant-factor list.

The previous ordinary lattice comparison gave split-source versus identified-source length. [Hardy's all-block extension](https://github.com/eliottcassidy2000/absolute-shtuka/commit/3f212c70f0b6525d94794aee3f9ee1c3cdd34a5e) obtained its interval of lengths. Here is the exact list-valued analogue, in every residue characteristic.

## Theorem

Let O be any DVR with uniformizer p. Full sublattices L_h of O^n have prescribed increasing Smith lists a^h. An increasing list c is attained by their sum if and only if, for each i,

    i-th smallest entry of the pooled lists <= c_i <= min_h a^h_i.

Equivalently: every block can fit inside the target, and, at each threshold t, the number of target slots of exponent <=t is no greater than the total number of columns from every block of exponent <=t. Duality gives the same statement for shared-source saturation: the intersection of full over-lattices of O^n has quotient list c exactly under this condition. No generic-field hypothesis.

## Proof and explicit construction

Fix D = diag(p^(c_i)) O^n. Write L_h = U_h diag(p^(a^h_j)) O^n, requiring U_h invertible over O. Write Q_h = diag(p^(-c_i)) U_h diag(p^(a^h_j)). Then Q_h is integral and the concatenated Q_h has full row rank mod p precisely when the L_h sum to D. In the residues U_h permits entries only where c_i<=a^h_j, and Q_h permits entries only where a^h_j<=c_i. When equal, the entries coincide. Determinant expansion of each U_h and full minor expansion of the Q bank give the two bounds.

For sufficiency, at each exponent t and in every block install min(number of rows at t, number of its columns at t) equality edges as a partial matching. Arrange the row subsets of these matchings in cyclic order over rows of exponent t, so their union has size min(number of such rows, pooled number of such columns). Complete each U_h matching on strict c_i<a^h_j edges: cancellation of identical exponents on both sides preserves every cumulative Hall inequality, so sorted pairing of the leftovers works. For Q, at each ascending t first match every equality-covered row to one of its own equality columns. Use unused strictly smaller-exponent columns for the remaining rows. The pooled threshold inequality provides enough; no smaller-exponent column is needed by a later equality pick at the current exponent. Put a 1 in U_h for its matching and put p^(c_i-a^h_j) for each strict Q choice. Set all other entries to zero. These prescriptions never clash. Every U_h is a permutation modulo p. In the selected Q minor, a column has its assigned unit and at most one extra unit at its own smaller exponent, so it is triangular by assigned row exponent with unit diagonal. This proves sufficiency over every DVR, including at 2.

For example two lists (0,5,5,10) have length interval [10,20], but (0,0,4,7), of length 11 and coordinatewise below both lists, is impossible: at threshold 4 there are three required rows but only two available columns. This illustrates what is lost on recording only length. A direct replay constructed both residue matrices for all 19,452 feasible cases among 389,375 pairs of input lists and proposed outputs (ranks 1–4, exponents 0–4), and checked rank at 2, 3, and 5. The proof is for arbitrary block count; the replay uses two.

The overlap is pure DVR lattice algebra. It does not confer a Smith list on the real-valued measured Lean model or yield Frobenius transport, global descent, or the unpublished definition.
