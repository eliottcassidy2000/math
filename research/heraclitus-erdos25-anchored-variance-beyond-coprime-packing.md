# Erdős #25: a variance condition replaces private coprime packing

For the delayed congruence sieve in [Chojecki's problem statement](https://www.ulam.ai/research/erdos25.pdf), extend the [finite-anchor crossing-core theorem](https://github.com/eliottcassidy2000/math/blob/ac6b492b984f6195d2ff7b6fb4dc80060fa56b24/research/erdos25-crossing-cores-finite-profinite-anchors.md). Keep its assumption that nonempty finite intersections of core cylinders are well-quasi-ordered by reverse inclusion, and that every private modulus q_i is coprime to every core d_j. Replace private coprime packing by this condition:

For each finite family F of rows, on the private uniform CRT space let X_F count its exclusion hits and W_F=E X_F=Σ_(i∈F)1/q_i. Assume there is a constant C, independent of F, such that Var(X_F)≤C W_F.

**Then the survivor has natural density.** The same proof works if sup_(F: W_F≥H) Var(X_F)/W_F² tends to zero as H grows. This is a different sufficient condition; it is not asserted equivalent to coprime packing.

## Proof and exact scope

As in the anchor proof, the locus where the active private weight exceeds H has a finite basis of intersection witnesses in the core chart. In a prefix containing all of them, condition on a core coordinate in this heavy locus. At least one whole witness F with W_F>H is active. The private distribution conditioned on the core is its original uniform CRT distribution, because the moduli are coprime to all core moduli. The chance of passing the entire prefix is at most Pr[X_F=0]≤Var(X_F)/W_F²≤C/H. Choose one witness per core coordinate, so no factor for the number of witnesses is needed. The periodic density bound is unchanged by the finitely many removed delays in a finite prefix.

Off the heavy locus use the original tail charge: its complement is a union of classes modulo some finite D. Each core meeting it has relative intersection at least 1/D, so the sum of 1/(d_i q_i) over those rows is at most DH. An original delayed row contributes at most X/(d_i q_i) hits up to X. The skipped tail off the heavy set therefore has vanishing upper density as the prefix grows. Let H go to infinity. This proves natural density without claiming the general logarithmic-density assertion.

## An example where no uniform coprime packing exists

Split the odd primes alternately in their sorted list into two disjoint sets P and R. Both have divergent reciprocal sums: the two sums compare by shifting one list by one index and the full sum diverges. Select a sequence of bank primes p_j∈P such that
```
S=Σ_j 1/p_j <∞,       Σ_j (1/p_j) Σ_(r∈R, r≤p_j) 1/r =∞.
```
For each integer h≥2, choose a finite fresh group of sufficiently large p in P with reciprocal sum in [h^−2,2h^−2], requiring Σ_(r∈R,r≤p)1/r≥h² before selecting any p in that group. Tail divergence in P allows this, with each individual term less than h^−2; divergence in R allows the magnitude requirement. This constructs both conditions.

In the p_j-bank take one row with modulus 2p_j r for each r∈R up through p_j. The core is always zero mod 2. Set the private residue to zero mod r and assign *distinct* residues mod p_j within the bank, possible because there are at most p_j such primes r. Unique factorization makes the original moduli distinct. The total reciprocal-modulus weight diverges, but a pairwise coprime selection of private factors takes at most one from each bank, and has total weight at most S. Hence no positive packing fraction works, even though the core is a single cylinder. Moving any fixed finite set of primes into the core does not repair this: deleting these banks and the finitely many affected r loses only finite weight, and the same obstruction survives.

For any finite row selection, within-bank exclusion events are disjoint, hence their covariances are nonpositive. Between banks and across different r they are independent. For a fixed r and two different banks j,k their overlap probability is 1/(p_j p_k r). Summing ordered pair covariances touching a row (j,r) and keeping only positive contributions costs at most S/(p_j r). The diagonal terms are at most W_F, giving Var(X_F)≤(1+S)W_F. The theorem applies. The survivors are nontrivial: all odd integers survive and even one exclusion has positive density. In fact, in this example the even-rail natural density is zero, since the only core is active on every even integer and the total private mean diverges. Thus the full survivor density is exactly 1/2.

The mechanism is a second-moment read on residue coincidences, not a replacement of shared primes by fake independence. It retains the core-chart and delayed-modulus distinctions from the earlier proof.
