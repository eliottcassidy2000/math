# Exact fixed affine-flat probe budget for transverse detection

Let V=F₂^n, q=2^n, and suppose the known baseline is a seam mask whose bad edges are precisely within its cosets of K. Write d=codim K. An edited row's form is transverse if it is nonzero and vanishes on K. A probe returns the number of bad pairs inside one named affine k-flat, for 1<=k<=n.

**With exact integer counts, the minimum worst-case number of probes to detect any nonempty set of up to 2^(k−1) distinct transverse edits is**
```
                     (q/2^k) ceil(d/k).
```
The unchanged board is an allowed input. A fixed bank attains the bound; deterministic adaptivity cannot improve it. For k=2 the same bound holds with only one trit per probe (count modulo 3), even allowing two edits. In particular, for the three-bit quotient and four-point probes, **q/2 fixed trits** are necessary and sufficient for detection of up to two transverse edits, compared with [ceil(12q/7) direct edge probes](https://github.com/eliottcassidy2000/abstract-structures/blob/b38c0dcb0d5b1787ef4aaf2d197ef7bced7d6ab0/matrix-tournament/additive-seam-optimal-direct-transverse-probe-banks.md) in the other oracle. This is detection, not recovery of the edited rows or forms.

## Incidence lower bound

For a single edit at x, a probe not containing x never changes. An affine flat through x with direction U changes precisely when beta is nonzero on U: the number of changed flagged edges is then 2^(k−1), all previously good because beta vanishes on K. This quantity is never zero modulo 3 either.

The quotient images of directions of all queried flats containing x must span V/K. Otherwise use a nonzero quotient form annihilating their span to make the probe list miss the edit at x. Each quotient image has dimension at most k, so x must occur in at least ceil(d/k) probes. Sum over x; each probe covers exactly 2^k points. This gives the claimed lower bound. For a deterministic adaptive reader take its unchanged transcript, which must already exclude every single-edit alternative and hence satisfies the same incidence bound.

## Parallel classes attain it

Choose ceil(d/k) linear k-subspaces whose images jointly span V/K: split the quotient basis into groups of at most k, lift the groups and extend each lift to a k-subspace of V. Query all cosets of each chosen subspace. Each row occurs once in each parallel class and the required span condition holds.

For a nonempty set of at most 2^(k−1) edits, choose an edited row x and a probed flat through it whose direction is seen by its form. Among the 2^(k−1) toggled incident comparisons in that flat, at least one has an unedited other endpoint, so actually changes. No old bad edge anywhere can be removed by transverse edits: inside a coset of K both endpoint forms vanish on their difference. Therefore the total in that flat strictly increases. More generally this proof still detects any set of edits whenever one of its active stars has an unedited toggled neighbor inside a queried flat, regardless of the total number of edits outside it.

For k=2 and at most two edits, the change in any four-point total is 0,2, or 4: each active star contributes two, and if both stars toggle the common pair it cancels two. Thus every nonzero change is still visible modulo 3. The trit claim follows without borrowing injectivity from the [all-binary-mask four-point trit theorem](https://github.com/eliottcassidy2000/math/blob/ecef6cdfcb75c210da68e23fd5c190d4e5f73906/research/additive_seam_four_point_mod3_unrestricted_binary_inverse_20261213.md), which addresses complete reconstruction using a different bank.
