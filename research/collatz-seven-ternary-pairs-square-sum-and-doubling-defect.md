# The 7, 21, 63 ladder: a signed recurrence, a square shell, and a doubling obstruction

Let N_k=7·3^k, a_k=(N_k−1)/2, b_k=(N_k+1)/2. This gives (3,4), (10,11), (31,32) and continues indefinitely.

## Signed Collatz and the square-sum boundary

Exactly a_(k+1)=3a_k+1 and b_(k+1)=3b_k−1. So both unhalved affine branches live on consecutive labels, but they are **different signed rails**. For even k the odd endpoint is a_k; for odd k it is b_k, since N_k alternates 7 and 5 modulo 8. In either case the odd endpoint is 3 mod 4. The corresponding signed shortcut lands at half the next raw endpoint, not on the next pair. This does not produce an orbit through the ladder. The actual + shortcut merges the first three pairs at 4, 10, 8, with approach lengths (3,0),(0,5),(64,2); see the [marked orbit audit](collatz-reciprocal-flat-certificate-and-topological-boundaries.md).

In the loopless square-sum graph on 1,...,b_k:
* The endpoints are never adjacent, since their sum N_k has 7-adic valuation one. They never have a common neighbor: two positive squares cannot differ by 1.
* For k≥1 their neighbor lists are exact translates: Nbr(b_k) = Nbr(a_k)−1. The matching compares the same squares. At the lower endpoint b_k cannot be square, since 2b_k≡1 mod 3. At the upper end N_k is not square; the extra candidate 2b_k for b_k itself is a forbidden loop. The k=0 exception is just 3—1 via 4, which would give b's invalid neighbor 0.
* The upper shell 2b_k=N_k+1 is a square **only** at k=2. If s²=N_k+1, s is even and s−1,s+1 are coprime odd integers with product 7·3^k. The only way they can differ by 2 is 7 and 9. Hence 64 is the unique discarded top shell of this type on this ladder. Different from the earlier 8/9 square-sum seam: at 31/32 the loss is at the upper boundary, while the shifted open lists still agree (5,18) versus (4,17).

## Bang–Zsigmondy and the Chan–Pak comparison

The multiplicative orders of 2 at 7,21,63 are 3,6,6. The last two have the same least clock despite the added factor of 3. The elementary factorization 2^6−1=3²·7 explains why 63 has no primitive prime (3 already appears at exponent 2, 7 at exponent 3). This is the [Bang–Zsigmondy exception](https://nntdm.net/papers/nntdm-29/NNTDM-29-4-724-736.pdf). More generally the order on N_k for k≥1 is lcm(3,2·3^(k−1)), by lifting the order at 3.

Here is a separate, sharp tournament statement. In a translation-invariant tournament on Z/N_k, relabel by x→2x. The minimum possible number of reversed arcs is exactly kN_k. Put an orientation on each difference class {d,−d}. Traverse its orbit under multiplication by 2. If the signed representative comes back to itself, every comparison can agree; if it returns to its negative, at least one comparison disagrees, and choosing signs along the orbit attains exactly one. Each disagreeing difference class gives N_k distinct unordered edges. A difference nonzero mod 7 never returns with a minus sign (2 has order 3 mod 7). Among the differences divisible by 7, for each additive order 3^j (1≤j≤k), 2 generates the units mod 3^j, and returns to the negative halfway round. This makes exactly one obstructed unsigned orbit per j. Independently replayed by direct residue traversal through k=5: minimum defects 0,21,126,567,2268,8505.

For an odd prime p≠7, the same proof on Z/(7p) gives defect zero if ord_p(2) is odd; if even, the minimum is 7p·(p−1)/ord_p(2). On Z/p the count is exactly one seventh of that. This is a **vertex-size** p-to-7p bridge, not a formula for the Hamilton-path counts H=p or H=7p in [Chan–Pak](https://arxiv.org/abs/2308.10214). The old [perfect eight-state obstruction](horned_eight_states_chan_pak_golden_quintic_20261213.md) instead forces 21|H and H≥189. In particular neither 21 nor 63 can be such a Hamilton-path count. The difference between the two tests is useful: the cyclic relabel measures oriented arc loss; the perfect-action result constrains Hamilton paths.
