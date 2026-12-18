# Optimal fixed dark-circle banks with wrong pair answers

Assume the full reference star is read correctly, so each of m=n−1 other labels has its known unsigned distance from the reference. Allow t arbitrary wrong answers among the *additional* pair reads. There can be one antipodal label, whose sign is immaterial and whose incident reads give no sign information. In the arbitrary weighted-circle model with m≥2t+3, the sharp number of additional fixed pair reads is

```
(t+1)m
```

when queries are distinct. Including the clean star gives (t+2)(n−1) total. The optimal extra graph is the (t+1)-st power of any labeled cycle, irrespective of the true circular order. If m<2t+3, a universal bank of distinct pairs does not exist (for t≥1 and at least two nonantipodal labels possible after deleting the antipode). This extends the [clean anchor-first budget](./dark-circle-anchor-first-reading-budget.md); the reduction to distances works for both band-edge and strict-gap jets.

## Coding criterion

A pair of nonantipodal sites distinguishes equal versus opposite signs, because the two candidate distances differ. Thus the extra bank encodes a sign word modulo common sign flip as the cut vector on its extra graph. Two sign words differ exactly on the cut of their disagreement vertices. When a label is antipodal, edges incident to it carry no sign information and must be ignored. The necessary and sufficient condition for correcting t arbitrary wrong reads is that every nontrivial cut after deleting any one possible antipodal vertex has size ≥2t+1, and likewise without a deletion. Sufficiency is unique nearest cut word. Necessity is the standard midpoint ambiguity on a cut of size ≤2t, using distinct unsigned radii so all sign patterns have distinct corresponding embeddings up to reflection. Arbitrary numerical corruptions do not weaken the upper bound: any value not among the two valid signs can be treated as an erasure at that edge.

The condition forces degree at least 2t+2 in the undeleted extra graph: delete one neighbor of each label and inspect its singleton cut. This gives the claimed lower bound by the handshaking identity.

## Attainment

Write k=t+1. The graph C_m^k has degree 2k when m≥2k+1 and its vertex connectivity is 2k. When m=2k+1 it is complete. Otherwise, deleting fewer than 2k vertices leaves at most one gap of k or more deleted consecutive vertices on the natural cycle; the remaining points can all be joined along the complementary arc by successive gaps of at most k steps. Thus the graph remains connected. Deleting one more, namely the antipodal label, leaves vertex connectivity at least 2k−1, and edge connectivity is at least that by the vertex/edge form of Menger's theorem. Consequently every residual cut has size at least 2k−1=2t+1, with exactly km named reads.

For t=0 and m≥3 this recovers the clean wheel. For one wrong extra read and six total marks, the optimal rim is K₅, using ten extra reads plus the five clean star reads. The sharp lower bound is posed for the reduced geometric model, not for simultaneous errors in the star or for a particular family of physically accessible mass profiles.

### Physical sharpness at the band edge

[Hardy's length-four gap construction](./hardy-dark-circle-generic-optimal-pair-jet-bank.md) realizes any positive weighted energy circle with every outgoing amplitude of modulus one, at λ₀=1, period 4n and multiplier (−1)^n. For the two ambiguous circle inputs in the lower bound, choose the same sufficiently large total energy E before building their individual gaps. Then their singleton jets, mark-period length and multiplier all agree. Consequently the fixed-bank lower bound is also attained by positive physical band-edge profiles when those are the side data, not just by abstract metric inputs.
