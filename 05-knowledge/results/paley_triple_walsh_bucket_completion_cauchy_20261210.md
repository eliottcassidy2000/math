# Paley triples: the exact bucket diagram beyond the halving bit

December 10, 2026. Follows [Euler’s triple tournament and elliptic halving observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796902572434529). The directed marked triangle determines seven of the eight Walsh coordinates of the sign histogram. The elliptic trace is precisely the one remaining coordinate.

Let p≡3 mod 4 be an odd prime, with distinct labeled roots r₁,r₂,r₃. Put χ the quadratic character extended by zero, and orient i→j when χ(r_i−r_j)=1. For ε∈{±1}³ let A(ε) count w different from the three roots with χ(w−r_i)=ε_i. Write d_i for the outdegrees and a_p for the elliptic trace of y²=∏(x−r_i). Then

    8A(ε) = p−3 + Σ_i ε_i(2d_i−2)
          + Σ_(i<j) ε_i ε_j [−1−χ(r_k−r_i)χ(r_k−r_j)]
          − a_p ε₁ε₂ε₃,

where k is the third index for each pair. Expand the indicator ∏(1+ε_iχ(w−r_i))/8 on nonroot w. For the linear coefficient, summing χ over the whole field gives zero; deleting the other two roots gives 2d_i−2 since χ(−1)=−1. For a pair, the whole-field nondegenerate quadratic sum is −1; deleting the third root subtracts its displayed product. The triple coefficient is −a_p by the affine point count, with zero contribution from all roots. This proves the entire formula and shows that the only possible difference between histograms in the same labeled tournament is a pure third Walsh component.

For the all-plus and all-minus patterns the linear contributions sum to zero. A directed cycle has pair correction 0, since every vertex has one outgoing and one incoming edge. A transitive triple has pair correction −4, from the source, middle and sink. Therefore in the cyclic case 8A(±±±)=p−3∓a_p; in the transitive case it is p−7∓a_p. This recovers the congruence mod 8 directly from integrality of the buckets, without requiring the halving lemma (which gives additional group structure).

At p=19, the triples (0,1,2), (0,1,8), and (0,1,12) have the same oriented pair signs (−,+,−), but traces 0,−8,+8 respectively. Their all-plus counts are respectively 2,3,1, and all-minus counts 2,1,3, by exact finite enumeration. So even fixing the entire labeled tournament—not only its isomorphism class—does not fix the triple acceptance count. Also with first two roots normalized to 0,1, the reflection x↦1−x and swap of the first two labels preserve the cyclic orientation and pair trace a with −a. Thus the average trace on the cyclic triples over that fixed edge is exactly zero. This is a finite-root diagram and not a claim about prime-pattern independence.
