# Gray pivot recoding over uniform and nested mixed radices

[Hadamard's binary prefix budget](hadamard_rule30_gray_pivot_prefix_budget_20261211.md) and [Gauss's mixed-radix pivot clock](gauss_one_sided_permutative_mixed_radix_odometer_20261211.md) fit together at the level of a precise divisibility condition. A Gray step here changes one digit in the Hamming graph (in the construction it adds 1 in that digit's cyclic alphabet). This concerns recoded readings, not a change to physical arcs.

Let time be the mixed-radix odometer with digit a_i modulo q_i≥2, least significant first. Write P_j=∏_(i≤j)q_i. The triangular pivot decoder makes all time digits through j available from the first j physical pivot reads. Each output digit is permitted a prefix budget.

## A necessary volume condition for arbitrary mixed radices

For any proper group S of output digits whose budgets are all at most j, one must have

    ∏_(i∈S) q_i < P_j.

Indeed every projected word appears, but the projection is periodic with period dividing P_j. In the equality case the P_j residues each have a distinct projection; every step then changes an output digit in S, so the other digits can never change. This strengthens the bare cardinality bound independently of the order or of any additive description of the decoder.

In a uniform alphabet q the condition says that the sorted minimum budgets are at least 2,3,…,k,k for k≥2, exactly as in the binary case. They are attained for **every q**, not just q=2. In particular all results that depend only on matching or relabeling these prefix budgets carry over to a common q. Uniqueness of the reflected binary Gray order does not carry over on this argument: even k=2 allows all Hamilton cycles of K_q square K_q under the same full budgets.

## A triangular Gray transform when each radix divides the next

Suppose q_i divides q_(i+1) throughout. Define

    out_i = a_i−a_(i+1) (mod q_i),   i<k,
    out_k = a_k.

Each output uses just prefix i+1 (the last uses all k). This is a bijection by backward substitution, even when the alphabet sizes vary. On an odometer increment with carry ending at j, all a_i with i≤j increment by 1 modulo their own radices, and the rest do not change. For i<j the two increments cancel in out_i: if a_(i+1) wraps, its loss of q_(i+1) is invisible mod q_i. The j-th output alone increments. The full wrap changes only the last digit by the same argument, so the listing is cyclic Gray.

Conversely the divisibility condition is necessary for **this difference transform**. If q_i does not divide q_(i+1), take an increment wrapping digit i+1 and all lower digits (or the full wrap when i+1=k). Then out_i changes by q_(i+1) modulo q_i, in addition to the intended higher digit: select the carry to end at the next index, or use the top in the full wrap. Thus a nondividing 2-to-3 seam needs a different transformation. The impossibility is only for this triangular difference ansatz; it is not a no-go for arbitrary mixed-radix Gray recoders.
