# Exact page-aware placement is polynomial even when the cap grows

The [exact page-loss law](https://github.com/eliottcassidy2000/math/blob/d9867dab1f50ecd393b4868950ae496e71402851/research/erdos600_norm_tensor_exact_page_profile_transport_20261214.md) counts random relabeling via the forbidden neighborhoods of two endpoints. Its fixed-cap derandomization enumerates at most b+2 images per template edge. The dependence of the **exponent** on b is unnecessary: after an arbitrary partial placement, the same two-endpoint hypergeometric calculation still works. This gives a deterministic algorithm attaining the exact expected retained edge count in polynomial time even for unrestricted page count.

**General carrier.** H and Z are simple graphs on N vertices. Every template edge of H has at least one triangle. Given a bijection from H to the allowed-pair graph Z, retain the union of template triangles whose three pairs land in Z. The algorithm below efficiently finds a bijection whose retained edge count is at least the average over all bijections. It does not optimize over every possible bijection.

## Conditional loss of an edge needs only its two endpoint images

Fix any partial bijection f, with r unassigned vertices and an unused image set R of size r. For an edge uv of H let W=N_H(u)∩N_H(v) be its named page set. For the e∈{0,1,2} still-unmapped endpoints enumerate their distinct possible images from R; mapped endpoints keep their images. Each hypothetical choice has exactly (r−e)! completions.

Write x,y for the endpoint images and R' for R with those e images removed. Let j be the number of template pages in W with unassigned images. Compute the number of completions in which uv is lost, for this endpoint choice:
```
If xy is forbidden:                        (r−e)!.
If xy is allowed and a mapped page works:  0.
Otherwise:                                 (u_bad)_j · (r−e−j)!.
```
Here u_bad counts the labels z∈R' for which xz or yz is forbidden. A mapped page works when both pairs are allowed. In the last line the j yet-unmapped page vertices are named and distinct, so there are exactly (u_bad)_j ways to assign their images all to the bad set, and (r−e−j)! arbitrary completions for everyone else. The convention (u)_0=1 handles an edge with no free pages, and the term is zero for j>u_bad. This counting does not condition on untouched template triangles and does not pretend the allowed pairs are independent.

Sum the counts over endpoint choices and divide by r! for the exact conditional loss probability. For the total retained edge count, linearity of expectation sums these conditional loss probabilities, with one common denominator r!. The page images never need to be enumerated, no matter how many there are.

## Deterministic construction and budget

Choose the next unmapped template vertex. Try all possible unused images; the current conditional expectation is the arithmetic mean of the trial expectations. Choose a maximum and continue. At completion the expected count is the actual count, no smaller than the original random-placement mean. The retained union is a subgraph of H, so all surviving edges have a triangle and no surviving edge exceeds any cap that H already had.

A direct implementation uses O(N^7) elementary arithmetic operations: N steps, ≤N trial images per step, ≤N² template edges, ≤N² endpoint choices per edge, and O(N) work per endpoint choice to compute the bad union or falling factorial. Intermediate factorial counts have O(N log N) bits. Adjacency can be held in two Boolean matrices and the page set for any edge read by scanning the corresponding rows; its storage need not scale like the number of triangles. This proves uniform polynomial bit complexity with no b in the exponent. Faster implementations can use bitset intersections or reuse conditional counts, but are not needed for the theorem.

In the norm product, choose the exact retained-count objective to inherit the known one-page and two-page coefficients and the growing-cap expansion. Unlike the earlier [one-designated-page algorithm](https://github.com/eliottcassidy2000/math/blob/2dfdcc824625d438f6beb450ab93bf893c5406ee/research/erdos600_norm_product_uniform_growing_cap_designated_pages_20261214.md), this uses every backup page and obtains the exact transport expectation without an enumeration over those pages. It is a deterministic embedding given a template, not an algorithm to find an extremal template or a proof of the unrestricted Erdős #600 gap.
