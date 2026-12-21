# Asymmetric mixed-arity midpoint trees: exact prime Smith spectrum

Extend Euler's [ternary midpoint tree](./euler-ternary-midpoint-tree-integral-seam.md) beyond constant arity or balanced depths. This records exactly the shared halves/thirds of any finite rooted tree, including alternating binary and ternary charts, with no independent half-choice assumption.

Let T be any finite rooted tree; each internal node v has b_v≥2 children. The recording map from integer leaf values keeps the root sum and, at each internal node, b_v−1 differences of child sums against the last child. It is square (the number of recorded entries equals the number of leaves), and invertible over Q by the local inverse.

**Theorem (all Smith factors from weighted longest paths).** Fix a prime p. Weight each internal vertex v by w_v=v_p(b_v). Define H_v recursively as 0 for leaves, and H_v=w_v+max_{c child of v} H_c otherwise. Write M_v=H_v−w_v. The number of Smith factors whose p-adic valuation is at least k, for every k≥1, is exactly
# { internal v : M_v < k ≤ H_v }.
In particular the largest p-adic Smith exponent is H_root, the maximal p-adic product weight along a single root-to-leaf branch.

Proof. Work mod p^k. On a subtree rooted at v, impose that every recorded contrast vanishes. The allowable root sums form an ideal p^{a_v}R of R=Z/p^k, with a_v∈[0,k]; every allowable sum has the same fibre size p^{e_v}. For a leaf, a_v=e_v=0. At an internal node all child sums must agree with a common t. Their common feasible ideal is p^{a}R, a=max a_c. Multiplication by b_v sends t to the parent sum. Its image ideal exponent is a_v=min(k,a+w_v), and each image element has p^{min(w_v,k−a)} preimages. Hence e_v=Σ_c e_c+min(w_v,k−a). By induction a_v=min(k,H_v), so the kernel of the full recording map with zero root sum has logarithmic size
log_p |ker mod p^k|=Σ_internal v min(w_v,max(0,k−M_v)).
Its successive k-difference is the claimed number of Smith exponents ≥k, since for a diagonal Smith factor of exponent j the kernel contributes min(j,k). This also determines the full Smith spectrum over Z: sort the p-adic valuations separately and multiply primes in matching ascending positions. The determinant absolute value is ∏ b_v.

## Explicit asymmetric example

A binary root with one ternary child and one binary child (five leaves) has b_v=(2,3,2). At p=2 the root contributes interval (1,2], and the binary child (0,1], so the only nonunit 2-factor is 4. At p=3 the ternary child contributes interval (0,1], and the other nodes have weight zero, so the only nonunit 3-factor is 3. The full Smith form is diag(1,1,1,1,12), not separate 2,2,3 factors.

Another tree with ternary root, two binary children and one ternary child (7 leaves) gives 2-adic factors 2,2 and 3-adic factor 9, hence diag(1,1,1,1,1,2,18). Both have similar local types but different global carries. The exact reconstruction depends upon the prime-specific longest path, not a single unweighted depth and not the number of children in isolation.

The local quadratic identity ∑ x_i²=(∑x_i)²/b+∑_{i<j}(x_i−x_j)²/b holds at every node. For nonuniform subtree sizes one obtains a globally orthogonal decomposition by weighting child means by their leaf counts (weighted variance decomposition); that alternative weighted map has different integer contrasts, and the Smith theorem above concerns the raw child sums, not a claim of unweighted orthogonality on arbitrary leaves.

Thus the old 2→3 square/hexagonal comparison gives an exact mixed-prime arithmetic budget on an arbitrary recursively assembled shape. It is a finite lattice theorem, not an absolute-shtuka height estimate.
