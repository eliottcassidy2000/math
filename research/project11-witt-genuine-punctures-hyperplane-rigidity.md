# Genuine Witt punctures cannot give a mixed-rank critical Fano allocation

[Cauchy's equality certificate](https://github.com/eliottcassidy2000/math/blob/b74026d8e8de8777da6dd1df12af69729d61d8cb/research/project11-witt-determinant-budget-equality-projective-certificate.md) partitions the projective linear factors of the chosen minors on a surviving slice. Arbitrary matrix pencils can simulate such partitions. Actual punctures in one common product bank satisfy an additional incidence condition, which rules out the proposed binary (2,2,3) critical profile when the whole effective mark space is three-dimensional.

## Exact hyperplane test

Work over a supplied finite unramified truncation with residue field F_q. Use modules V,A, a fixed bilinear product, target P=VA, and punctured products P_i=V_i A. A mark set repairs all when P_i+Σ_j v_j A=P for each i. Fix a protected U contained in all V_i and let D=V/(pV+U) have dimension n. Discard punctures with P_i=P. Suppose each remaining puncture can be repaired by one mark on its own. Then n−1 marks fail to repair them all **if and only if** both conditions hold:

1. Every hyperplane H in D is the residue image of some active V_i.
2. Every such H is genuinely product-deficient: P(H)≠P, where P(H) is the product of its full inverse image in V with A.

In particular every active puncture in a failing family has codimension one in D. At least (q^n−1)/(q−1) distinct active punctures are necessary. Conversely that many suffice for a genuine failure: the [rank-one trace chart](https://github.com/eliottcassidy2000/math/blob/b906b6092085492ce659e8f6a1f57bc972da0b1f/research/project11-witt-cyclic-punctures-many-mark-sharp-geometric-threshold.md) realizes it with every puncture cyclic.

**Proof.** Lifts of a basis of a hyperplane span its full inverse image modulo pV and U. The products of pV are in pP and Nakayama makes passing in P/pP equivalent to actual repair. Products of U are already available at every puncture. Therefore testing n−1 marks is equivalent to testing all hyperplanes of D; any smaller span extends to one.

If a hyperplane satisfies P(H)=P then it repairs *every* puncture. Thus failure forces every H to be deficient. Now if V_i projects to codimension at least two, take any individually successful mark v. The residue image of V_i together with v lies in some H. As P_i+vA=P, this forces P(H)=P, contradiction. An active V_i cannot project onto all of D either, by Nakayama. So each active V_i projects to a hyperplane H_i. For H≠H_i, the two subspaces span D and together their products span P. For H=H_i, the test fails exactly when P(H)≠P. This proves both directions.

**At the determinant equality.** Take n=s+1 and total missing generator rank (q^n−1)/(q−1). A failed family would need at least that many active punctures, so every rank is one and each hyperplane occurs once. With q=2 and n=3, three actual punctures of ranks 2,2,3 therefore *always admit two common marks*, as do any six individually one-mark-repairable genuine punctures, regardless of their ranks. The restriction is important: a three-dimensional slice of a larger mark space need not contain the punctures. The proof does not rule out higher-rank equality in larger effective ambient dimension.

## Reusable shortcut for further codimensions

If a single puncture has image of dimension d_i in D and admits k_i individual marks with d_i+k_i≤s, then s marks suffice for *the entire family*. Take the span of its image and individual repairs and extend to an s-space (if s≥n, use a basis). The product of that span already fills P after reduction; any other puncture can use the same marks. In particular a higher-codimension individually one-mark-repairable puncture is not worse at the hyperplane stage: it furnishes a common repair immediately. This argument requires the actual factorization P_i=V_i A, not just coincident dimensions or chosen minors of unrelated quotient maps.

## Three archive parallels

- [Normal-basis determinant atoms](https://github.com/eliottcassidy2000/math/blob/a4e0b2fa33f9898a0163d4bf7a67ae10645e8bbf/research/frobenius_determinant_mark_vs_trace_normal_basis_gcd_atoms.md): a marked determinant can split an atom without selecting a new orbit. Here a possible determinant partition need not be realizable by puncturing the bank.
- [Universal three-row Pollock seam](https://github.com/eliottcassidy2000/math/blob/8301375e74f783f8e67012adddcefdf1ecc715c9/05-knowledge/results/hex_harmonic_universal_pollock_seam_20261207/README.md): a single compatibility relation makes one edit work for multiple polynomial families. Here the whole-target span, not separately optimized repairs, makes one mark bank work everywhere.
- [Pell fibers in noninterleaved Pollock cells](https://github.com/eliottcassidy2000/math/blob/85ebae34bac4ead23ebb269099e4992f4eafc35a/05-knowledge/results/riemann_pollock_singular_pell_logarithmic_fibers_20261210.md): the order cell forces a norm restriction before counting. The genuine-product condition similarly restricts which formal allocations are admissible before the determinant count.

No cross-prime or source-height conclusion follows.
