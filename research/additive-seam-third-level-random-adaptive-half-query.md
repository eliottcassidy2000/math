# Randomized adaptive third-level half reader: about 0.270q queries

For a third-cost seam on q=2^d rows, the [sharp fixed bank](https://github.com/eliottcassidy2000/math/blob/8fd9adbb392bd6c2c9a7c7c6549bd02c6b7e12c0/research/additive-seam-third-cost-fixed-half-query-lower-bound.md) needs 2(q−2) scalar half reads. The [deterministic first-hit bound](https://github.com/eliottcassidy2000/math/blob/005fc751e5f19b08163055c1d350693cbf5079b5/research/ramanujan_additive_seam_named_half_first_hit_query_budget_20261213.md) answers a different problem. Here an exact, randomized, adaptive algorithm reconstructs the whole mask in at most
```
(q/8) + [1+7(q−8)/72] + [1+21(q−8)/440] + d+6
                     = (1069/3960)q + O(d)
```
expected scalar reads on *each* legal mask. This is an upper bound, not an optimality claim.

The [third-level half table](https://github.com/eliottcassidy2000/math/blob/f3fad12bd2b4b181039fc65989a5f9c50c98f536/research/additive-seam-third-cost-half-decoder-and-bandwidth.md) makes either of the two scalar half reads at a normal lambda an exact membership query for W=K^perp: costs with lambda in W have the high four-fiber baseline, disjoint from the other two possible values. The three-dimensional space W has seven positive nonzero normals. Once W is known, choose d independent normals outside W and read one fixed side of each: each tells the side containing the edited row x. The exterior spans because it has q−8 points, more than a proper subspace can contain. Six equality tests at the sides containing x then recover the edit beta.

## Learn W by a sequence of random quotient scans

Keep the span L of already found positives. Membership in W is constant on each L-coset. Skip the zero coset, and any coset containing a known negative. In the remaining cosets, assign fresh independent uniform priorities and query one representative from each in priority order until the first positive. Enlarge L by that representative and repeat. Each stage finds one independent positive, and after three stages W is known. All randomization only affects cost, never correctness.

At the first stage the minimum priority T among the seven positives has Beta(1,7) law. The expected first position is q/8. Conditional on T=t, each outside-W point failed to be queried with independent probability 1−t. After quotienting by the first positive, every eligible negative coset must have *both* of its points unqueried. There are (q−8)/2 such cosets before filtering. Hence their expected count after filtering is (q−8)/2 · E[(1−T)^2]=7(q−8)/18. There are three positive nonzero cosets, so the second expected first-positive position is 1+7(q−8)/72.

At the second stage the first positive's new priority S has Beta(1,3) law independent of T. Its identity, which determines the next quotient, is independent of the negative priorities as well. A negative coset in the rank-two quotient has four original points and consists of two rank-one cosets. All four original points must have survived the T cutoff and both surviving subcosets must have survived the S cutoff. Conditional on the two cutoffs the probability is (1−T)^4(1−S)^2. Thus the expected count of negative cosets for the last stage is (q−8)/4 · (7/11) · (3/5)=21(q−8)/220. Only one positive coset remains, giving the stated last-stage expectation.

The crucial distinction is that a negative scalar test rules out its entire coset once a positive span is known. Repeating randomly without this quotient update wastes most of the opportunity for adaptation.
