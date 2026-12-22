# First-kill summability strictly improves the intrinsic delayed-sieve boundary

**Proved, restricted improvement for Erdős #25.** Extend [the intrinsic local-summability boundary](https://github.com/eliottcassidy2000/math/blob/193e4ad423298fa8ad4a710a5912a0286fa3704a/research/heraclitus-erdos25-intrinsic-local-summability-boundary.md). That condition uses the row cylinders themselves. Taking only *first-kill* pieces gives a smaller canonical boundary and can eliminate the entire apparent obstruction, even when the old boundary contains a positive-measure survivor. It does not yet settle the unrestricted logarithmic-density problem.

Let the distinct moduli n_i be increasing, and B_i the class a_i mod n_i in the profinite integers. Exclude row i only at integers x≥n_i. Define the disjoint clopen first-kill pieces
```
E_i = B_i \ union_{j<i} B_j .
```
The actual removed positive integers are exactly the union of E_i restricted to x≥n_i. In fact for any x hit by some row, its least row index is i iff x∈E_i; if that row is not yet active, no later matching row is active either. Thus this replacement is exact for the delayed problem, not just for Haar densities.

Let K_eff be the complement of the union of all basic clopen neighborhoods U satisfying
```
sum_{i:E_i meets U} 1/n_i < infinity.
```
Write S for the undelayed survivor and δ=μ(S). Then
```
0 ≤ δ − lower_d(A) ≤ μ(S intersect K_eff),    upper_d(A)≤δ.
```
Indeed, given a clopen O containing K_eff, its compact complement is covered by finitely many summable neighborhoods. Consequently the total reciprocal weight of E_i meeting O^c is finite. The tail outside O has upper density tending to zero: every point admitted from E_i is from the original delayed row, which has at most X/n_i hits at most X. This charges the original moduli without paying the much larger intersection periods of E_i. Inside O the late losses are bounded by the finite-prefix survivor in O. Its asymptotic density is its Haar measure (finite prefix delays are finite errors), decreasing to μ(S∩O). Shrink O down to K_eff using clopen outer approximation. The upper-density bound uses all finite prefixes. This proves the assertion.

Since E_i⊆B_i, K_eff is contained in the older intrinsic boundary K_*. Vanishing of μ(S∩K_eff) is sufficient even when no core-factor choice can make the old heavy boundary harmless.

## A strictly stronger example with positive surviving old boundary

Work on the 2-adic coordinate. Construct disjoint clopen cylinders J_j with moduli 2^{e_j}, where e_j are strictly increasing, whose union O is dense but has measure less than 1/4. To construct them enumerate the basic cylinders of the 2-adic integers. Whenever the next listed cylinder has not yet met a previously removed piece, choose inside it a subcylinder of a new strictly larger modulus and mass less than 2^{−j−3}. The resulting union meets every basic cylinder; its complement is a closed nowhere-dense set of measure greater than 3/4. It is nonempty.

Insert a generator row of modulus 2^{e_j} with exactly cylinder J_j. Also insert every redundant row of modulus 2^{e_j}q, for every odd prime q, choosing any congruence whose core in the 2-adic coordinate is J_j (for example require residue zero modulo q and use CRT). All moduli are distinct because the e_j are distinct, and the whole countable family can be ordered increasing. Each redundant row comes after its generator and is contained in it. Therefore its E_i is empty. The only nonempty first-kill pieces are the disjoint J_j, and their reciprocal-modulus weights sum to less than 1/4. Thus K_eff is empty. The delayed survivor has natural density greater than 3/4, by the exact theorem above (or the direct convergent tail bound).

On the other hand K_* contains the entire undelayed survivor S in the full profinite integers. To see this, take any basic cylinder U meeting S, with modulus D=2^e D_odd. Its 2-adic projection meets O by density, hence some generator J_j overlaps it. For every odd prime q not dividing D, the redundant row at that generator meets U: the 2-adic residues are compatible and the zero q residue is independent of the prescribed odd residues of U. Their sum of reciprocal moduli is 2^{-e_j}Σ_{q∤D}1/q=infinity. So U is not summable. This holds at every surviving point, giving μ(S intersect K_*)=μ(S)>3/4. In particular even the best possible core choice from the earlier theorem cannot recover this improvement. Redundancy is an actual dynamical fact, not an arithmetic refactorization.

The geometric mechanism is the [local-update/global-read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md): row membership alone does not say whether a hit is new. The next target is to control the part of K_eff with positive surviving mass using bounds on *partial* first-kill pieces rather than just testing whether they are nonempty. No general result for that boundary is claimed.
