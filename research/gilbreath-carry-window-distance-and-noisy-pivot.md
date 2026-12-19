# The 69-cut Gilbreath window as a distance, not just a feasibility test

Use the [finite five-row witness census and exact splices](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md). Fix the first j true half-gaps, 29≤j≤44. Use the middle cut 1985 and any subset B of later cuts up through 8192, one read per physical address. A later read can be either the true upper threshold or exact endpoint equality. Count distance in **reports**.

## Trusted pivot

If the middle read is trusted and always agrees with the true tape, the exact distance among all remaining bad tapes is

- upper at 1985: number of B cuts strictly before 5803;
- exact at 1985: number of B cuts strictly before 5872.

Thus the **distance gain** is the number of selected cuts in [5803,5871], although they all detect the same underlying carry. This isn't 69 independent state coordinates. It can still be 69 units of Hamming distance against independently altered *reports*.

Proof: conditional on the cheaper carry all such tapes fail every later read before 5803, while a single bad tape matches every exact endpoint thereafter. Conditional on the zero carry the same pair of facts holds with 5872. For the trusted upper read, take the lesser of the two distances. The witnesses for prefix 44 also satisfy all smaller prescribed prefixes in range, and the exclusions for prefix 29 apply to every stronger prefix; no re-enumeration is needed.

## Untrusted pivot

Now let B consist exclusively of cuts at or after 5803, let w count the selected cuts in [5803,5871], and charge the pivot as one potentially corrupted report along with the others. Upper gives distance zero, and exact gives **min(1,w)**. For the upper bound, the cheaper bad carry misses only the upgraded pivot and agrees at every address in B. For the lower bound when w>0, a bad tape either misses the pivot, or passes it and misses all w window cuts. When w=0 the zero-carry bad tape matches all reads.

In particular, no number of extra window reads protects against even one erasure at the pivot. With a trusted exact pivot and independent noise on the late reports, the exact requirement is 2t+e+1 selected window addresses to tolerate t wrong reports and e flagged erasures (up to the available 69). The clean separation, per-address error model, and trusted-register assumptions should not be conflated. These are finite panel statements, not a prime-gap theorem.