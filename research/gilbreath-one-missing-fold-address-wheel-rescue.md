# A one-address fold defect can rescue an odd wheel only with the right signs

Combine the [one-missing inverse address classification](./gilbreath-fold-single-missing-address-sharp-span.md) with the [sharp saturated wheel capacity](https://github.com/eliottcassidy2000/math/commit/3f80946fb10d4664edded78a8ab5c92395cd6ce7). The wheel test in that theorem uses unsigned crease sizes up to sign. Removing a *named end* changes that: the same signs now need to align with the missing address.

Consider target heights {0,d}, d>0, and k≥2 folds with exactly one address missing from full capacity. For an odd prime p≥5 with p∤d, suppose there are at least p−3 nonzero internal crease residues among c_2,…,c_k. Then the packet misses a residue mod p **if and only if**

1. there are exactly p−3 internal creases in total (k=p−2);
2. the entrance defect deletes the reflected largest suffix address, not the branch that would duplicate zero;
3. every internal crease is **+d/2 mod p**, without an independent choice of sign.

The surviving residues are then exactly p−1. In particular the one-missing span saving does not automatically buy one more step of admissibility at every prime.

## Proof

In the reflected-end case the packet before discarding the invalid negative input is the distinct signed address box

    c_1 + {±c_2} + ... + {±c_k} + {−d,0,d}.

The smallest integer member is the deleted address c_1−Σ_(i≥2)c_i−d. It remains a formal address for counting reductions. In the other one-defect case the same formula is a multiset with one duplicate integer (the input coming from the zero suffix point). Erasing a duplicate cannot change its residue support.

Each nonzero crease enlarges a nonfull support over F_p at least one, by adding two distinct translates; thus p−3 nonzero creases suffice to fill the whole wheel. Any further crease, including a zero one, multiplies the minimum representation count by at least two. Equivalently commute the two-point summands, fill p with the first p−3 nonzero ones, and then count both choices of each remaining summand. So one erasure can only matter when k−1=p−3. More generally the minimum full-box multiplicity is at least 2^(k−1−(p−3)) whenever there are ≥p−3 nonzero marks; deleting fewer named addresses cannot rescue any residue.

If one residue has a unique representation with k−1=p−3, remove any chosen crease. The remaining box cannot already be full: otherwise both signs of that removed crease represent the claimed unique residue. It therefore has size exactly p−1, the minimum from growth. The saturated-wheel classification gives that all of its nonzero crease sizes are ±d/2. Apply this to every removal (p−3≥2) to conclude that all original sizes are ±d/2.

With those sizes the residue set, before adding the common c_1 translation, is a single progression of p distinct positions with step d. Their multiplicities are the coefficients of (1+T+T²)(1+T)^(p−3). The two endpoints and only the two endpoints have multiplicity one. The deleted integer address uses terminal digit −d and the minus physical sign of every crease. Its terminal digit forces the **lower** endpoint representation, so the deletion removes a residue iff all its physical minus signs also give the lower residue step, namely c_i=+d/2 mod p for each i. This proves the criterion.

If p divides d the three terminal addresses have the same residue, so no residue already present in the formal box has multiplicity below three; one erased address never changes the support. At p=3 with p∤d the terminal packet already fills the wheel, and one older crease makes every residue at least double; the hypothesis k≥2 covers this case. In all statements admissibility means only a missing residue in a fixed wheel, not simultaneous or consecutive primality.
