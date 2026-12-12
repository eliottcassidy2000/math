# The exact depth-four signed Pascal endpoint chambers

2026-12-12. Sharpens [Euler's signed dyadic zigzag criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797062167541979) at the first nontrivial double scale. The integer endpoint shortcut does not require the raw comparisons to alternate; two other orientation types are possible. This is a classification on open strict chambers, not a statement about accidental equalities or ties.

Write d_i=x_i−x_(i+1)=s_i a_i (i=0,1,2,3), where a_i=|d_i|>0, and set b_i=|a_i−a_(i+1)|, e_i=sign(a_i−a_(i+1)), i=0,1,2. Assume adjacent comparisons in these and the subsequent rows have no ties. On a fixed orientation chamber, the signed polynomial for the fourth-row apex, before the final absolute value, agrees up to sign with x_0−x_4 exactly in these two cases:

1. b_1 is a strict peak or valley in (b_0,b_1,b_2), and (s_0,s_1,s_2,s_3) = ±(e_0,−e_0,−e_2,e_2).
2. b_0,b_1,b_2 are strictly monotone, e_0=e_2=−e_1, and (s_0,s_1,s_2,s_3) = ±(e_0,e_0,−e_0,−e_0).

The first case admits a raw orientation (+,−,−,+), and the second (+,+,−,−); neither is the alternating zigzag. For instance the integers (12,8,9,15,13) and (8,4,1,6,7) have these respective orientation types and fourth-row apex 1, exactly the endpoint gap.

**Proof.** The endpoint difference is sum s_i a_i. Applying two more absolute differences to b yields either |b_0−b_2| in the peak/valley case, or |b_0−2b_1+b_2| in the monotone case. The corresponding coefficient vectors in the four a variables are

    (e_0, −e_0, −e_2, e_2),
    (e_0, −e_0−2e_1, 2e_1+e_2, −e_2),

respectively. The second has all entries of magnitude one iff e_0=e_2=−e_1, giving the asserted vector. The a coordinates are independent on an open chamber: fixing the raw signs determines x up to translation from any nearby positive a, and small perturbations preserve the other comparisons. Thus equality of these absolute linear forms throughout an open chamber forces vector equality up to a common sign. Conversely either stated vector condition gives the exact shortcut by inspection.

**Arithmetic use.** If every sliding elementary comparison of depth four belongs to one of these allowed chambers, the entire row is |x_(i+4)−x_i| without reducing modulo 2. If that row lies in {0,d}, raw normalized gaps are periodic modulo d along stride four. For any odd prime ℓ|d, the sum of four consecutive normalized gaps is then constant modulo ℓ along the stride; a long enough word of true consecutive primes avoiding ℓ forces that stride sum to be zero mod ℓ, since a nonzero stride sum steps through every residue. This uses the actual tournament orientation (including the monotone branch with a signed middle coefficient), so does not infer odd-prime period solely from a binary Pascal identity. The same gate can be tested again on the stride-four lanes, giving a sufficient 4-adic recursion, not a claim that all prime cones enter it.
