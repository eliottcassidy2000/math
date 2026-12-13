# Exact erasure signatures for a faulty Pascal guard

This complements the [weighted paired-Pascal atlas recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/a5b00b3b77b54b3747ffadce6e1ee3a3efba9c2a/abstract-concepts/fault-tolerant-parity-guards-paired-pascal-fold.md). That recurrence chooses a cheapest surviving guard. Here the unit-read model admits a closed-form count of the *smallest adversarial erasure sets* and a simple two-hot-pin distance. These are parity-model statements, not claims on actual prime gaps.

Let C(P,H) be the evaluation code on P=2^m sites spanned by binary digit monomials numbered 0,...,H−1, with 1≤H≤P. The Newton columns are the same monomials modulo two. There is one trusted hot pin s (value 1), and every other site offers one zero read. Write Q for the least power of two ≥H and R=P/Q. The code is exactly the Q-site code repeated R times.

**Minimum witnesses.** If H=Q, the smallest word with the pin hot has support just the pin's residue modulo Q, with weight d=R. Otherwise put L equal to the least power of two ≥Q−H. Then d=2R. Every minimum witness consists of the pin's residue modulo Q and one other Q-residue congruent to it modulo L, taking all R physical copies of each residue. There are B=Q/L−1 witnesses through the pin.

Proof: on Q sites the exact dual is C(Q,Q−H). The monomial dot product is zero unless the two digit masks have bitwise OR Q−1; for indices a<H,b<Q−H, their OR is at most a+b≤Q−2. Dimensions add to Q (the evaluation matrix in ascending mask order is triangular). The dual constant rules out odd weight. A weight-two support exists exactly when its two check columns coincide. The active single-bit monomials in the dual are precisely the bits below log2 L; those bits determine all other columns' entries as well. Hence the columns coincide exactly in the claimed residue classes. Since Q−H≤Q/2, every pin has a twin. The general decreasing-monomial framework is described by [Bardet, Dragoi, Otmani and Tillich](https://arxiv.org/abs/1601.06215); the consecutive cutoff gives this explicit congruence test.

**Fault versus erasure cliff.** Full availability tolerates e erroneous zeros exactly when e≤d−2. If no e≥0 qualifies, there is no guard even without erasures. For 0≤e≤d−2, the smallest erasure size that destroys feasibility is r=d−1−e. Its masks are precisely the r-subsets of a minimum pinned witness with the trusted pin removed: an erasure of r cells cannot hide a larger word, and these subsets leave at most e visible ones. If H=Q their number is binom(R−1,r). Otherwise their number is
```
B binom(2R−1,r) − (B−1) binom(R−1,r).
```
Any two distinct witness supports share exactly the pin's Q-residue. After removing the pin their common part has R−1 sites and is identical for all choices. This proves the count by separating the common masks from masks that use a twin. Thus one can list every smallest obstruction without running the weighted recurrence.

**Example.** For P=8,H=3 the hot words of least weight through 0 are the three pairs of residue classes modulo four containing 0. The one-error budget is destroyed by exactly nine two-erasure masks. The two-error budget is destroyed by removing any one of the seven other sites. For H=5, erasing site 4 alone defeats the error-free guard, and no one-error guard exists even without erasures.

**Two trusted hot pins.** If H<Q, two pins belonging to the same residue mod L still admit a witness of weight 2R, including the case where they already share one Q-residue. If the pins are in different L-classes, the minimum becomes 4R: no pair can cover both, odd weights are forbidden on Q sites, and choosing a twin for each pin gives a four-site sum. If H=Q the weight is R times the number of distinct pinned Q-residues. These results ignore trusted cold pins. In particular the H=5 example changes sharply if a second trusted hot pin lies outside the first pin's twin class.

**Replay.** Exhausted P=2,4,8, every H, and every smallest-erasure candidate for all feasible e (23 parameter triples). Also checked every second pin over those widths against the stated two-hot bound.
