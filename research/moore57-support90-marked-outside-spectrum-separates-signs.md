# One color mark separates the two cycle censuses in the 90-site outside spectrum

This answers the ambiguity left by the [combined outside spectrum](https://github.com/eliottcassidy2000/math/blob/28ba9cc75e5317fbb3e2192b716d7218b84d3e4c/research/moore57-support90-two-sign-outside-walk-spectrum.md). In the conditional equality layout, take the adjacency H of all 3,160 outside vertices. Mark just the **set of positive five-packets**, not their support anchors or individual five-sets. The resulting spectral read recovers the two support-cycle partitions separately.

Let D+ be the diagonal selector of those 90 marked outside vertices. For an eigenvalue t of H write E_t for its spectral projector. The needed measurement is the marked trace `tr(D+ E_t)`, equivalently the sum of local spectral masses of the marked vertices. The eigenvalues we use are t=−1−λ with λ in [−2,2], where λ is a cycle eigenvalue; the main 7 and −8 eigenvalues and the two constant-sector quadratic roots lie outside this interval of t. Thus none aliases these reads.

For λ≠2, let m+(λ) be the multiplicity on the positive support cycles. Then
```
tr(D+ E_{−1−λ}) = m+(λ) · (11−λ−λ²)/(56−λ−λ²).
```
Indeed all such cycle eigenvectors in either bank are sum-zero. The embedding L^T into the outside space has squared norm multiplier 56−λ−λ² from the [joint outside Gram](https://github.com/eliottcassidy2000/math/blob/dd7da4a0d0af304ea219c0d01628c84a61302e0a/research/moore57-support90-joint-outside-gram-smith.md). Its restriction to the positive five-packet coordinates for a positive eigenvector is N+^T and has squared norm multiplier 11−λ−λ² by the [single-bank Gram](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md). The corresponding restriction for a negative eigenvector vanishes. The two embedded banks are orthogonal, and these images exhaust this eigenspace by the outside-spectrum formula. The ratio is strictly positive throughout the allowed λ range, so the marked trace recovers the positive multiplicity exactly. Subtract from the total for the negative sign.

At λ=2 there is one extra centered global sign vector, separate from the intra-bank centered constants. Its image is proportional to the signed five-packet vector, so exactly half of its norm is supported on the marked positive bank. Each of the m+(2)−1 other positive directions contributes 5/50 by the same Gram argument. Therefore
```
tr(D+ E_{−3}) = 1/2 + (m+(2)−1)/10.
```
This also reads the separate numbers of cycles.

Finally, for each candidate length j≥5 the eigenvalue 2cos(2π/j) has multiplicity twice the number of cycles whose length is a multiple of j, on whichever bank is being measured. Descending j recovers each partition. The marked trace distinguishes signs while leaving unlabeled rotations of each cycle unresolved; no existence verdict for the equality case or Moore-57 is asserted.
