# An extra adaptive read is forced by neighboring Arf fibers

The [adaptive one-lie guard](https://github.com/eliottcassidy2000/math/blob/a16dcd5bf613a0c884ec2409b668cf0876632824/research/witt-arf-sign-noisy-fixed-linear-codes-and-adaptive-guards.md) gives exact costs for up to two binary pairs and an upper bound in general. Here is a general lower bound which matches that upper bound for **2≤U≤q²−1**. The boundary is local to the noisy rank problem, not a statement about matrix-frame descent.

## Statement

Let q be a power of two. The unknown vector has U symplectic pairs over F_q plus δ∈{0,1} active radical coordinates, with
```
f(x,y,z) = Tr_{F_q/F_2}(sum x_i y_i + δ z).
```
Queries are arbitrary F_q-linear forms, scalar answers, and at most one answer is changed adversarially. If U≥2, or U=1 and δ=1, the worst-case adaptive cost is at least **U+4**. Therefore for 2≤U≤q²−1 it is exactly U+4, with either choice of δ. The active radical with U=1 also has exact cost five in every such field. In particular a binary three-pair sign takes exactly seven, with or without the active radical.

## The three-read obstruction

Suppose U+3 reads suffice. Fix a clean transcript after U queries on which the answer is still nonconstant. Such a transcript exists by the [honest U+1 lower bound](https://github.com/eliottcassidy2000/math/blob/f990e39196030a12e74a72b68a27e3dc0f1a5c2c/research/arf-sign-subfield-query-exact-budgets.md); if every clean transcript at U fixed the answer, there would be an honest U-read algorithm. We may pad shorter paths and the first U query forms on this transcript are now prescribed, giving a map A with common kernel K.

The next query must make the sign constant on every clean-value fiber. Otherwise two still-unspent inputs of opposite sign would remain with just two reads, impossible with a single lie (their answer sequences can be kept compatible for both queries). Translation along the intersection L of K with this query's kernel therefore preserves f throughout the original clean affine fiber. Differencing and scaling vectors over F_q shows that the polar form annihilates L×K. The polar form on K factors through a quotient of dimension at most one, hence vanishes. Thus K is isotropic and has dimension at most U+δ. Since only U forms have been read, it has precisely that dimension, all first forms are independent, and K contains the full radical.

On the clean affine fiber the sign is the trace of a nonzero F_q-linear functional w on K plus a constant. The first of the final three reads has restriction proportional to w: preservation under translations in its kernel implies that the trace of w vanishes there, and field scaling makes w vanish there itself. Thus L=ker(w on K).

Pick one reported value of that first final read consistent with the clean fiber. The clean sheet A=b at that value has unspent lie allowance and one sign. Another clean A=b sheet, with a different scalar answer and the opposite sign, is present with the lie already spent on this very read. Both sheets are affine copies of L.

For each i=1,…,U, there is also an actual sheet in A=b+e_i consistent with spending the lie on first-stage reply i and answering the current read truthfully. Each such sheet is again a copy of L. Moving from the clean fiber to this neighboring fiber changes the sign derivative along K by the polar form against any lift of e_i. These U changes form a basis of the linear functionals on K vanishing on its radical: the perfect pairing is between the polar quotient of K and the quotient of the whole space by K. When U≥2 at least one is not proportional to w, and the same holds when U=1 with active radical (w is nonzero there). Hence some spent neighboring sheet has **both signs**.

Two queries remain. Any next query must send all unspent clean vectors to answers disjoint from those of every spent opposite-sign vector. If a truthful answer were shared by such a pair, the unspent vector could mimic the spent vector's last truthful answer. Since the other clean sheet is entirely spent opposite-sign, the next query must vanish on the direction L, or both sheets would realize every field answer. It is therefore constant on the mixed neighboring sheet as well. Its answer there must be different from that of the unspent sheet, and need not be the same as on the other clean sheet if q>2.

For q=2 the other clean sheet and the mixed neighboring sheet are forced into the same remaining branch. The final query must be constant along L to avoid a collision with that uniformly signed clean sheet, yet must vary along L to read the mixed neighboring one. Contradiction. **For q>2, use instead the stronger observation that on K the second query is proportional to w (it vanishes on L).** The spent clean sheets at all possible old first-of-three values are present, because that scalar reply may have been changed to the reported one. For each scalar value r on the second query different from the unspent value, the corresponding clean sheet exists if this proportionality is nonzero; its sign may equal either sign, but it is a uniformly signed copy of L. Therefore any such branch containing the mixed sheet fails the final read. If the proportionality vanishes, all old clean sheets have the same second-query value, which already violates the required separation between the unspent sheet and the opposite-sign clean sheet. This proves the obstruction for all q of characteristic two.

## Matching upper bound in the stated range

Read all U first entries and their sum. If the sum checks, the first entries are correct and three direct reads of the resulting sign functional withstand the lie. If the sum fails, the lie has been spent, its additive value is determined and at most U+1 affinely independent first-entry vectors remain. Two field reads can label and identify them when U+1≤q², after which one more read evaluates the sign. The worst total is U+4. For U=1, δ=0 the isotropic-neighbor argument fails exactly as it should: the known optimum is four. For U+1>q² this proof leaves a gap to the known upper bound.

The binary exact minimax was independently checked at U=3 (six queries fail for both δ). The analytic argument concerns the complete linear menu, not the source of a physical residue observation.
