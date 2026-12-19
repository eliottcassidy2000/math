# The single-tag height spectrum has exact holes just above powers of two

The [tagged padding construction](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) uses a different leaf tag for excess 1 or 2. If every leaf must carry the **same** symmetric tag, those sizes really do affect the height. Let L be the number of leaves and H=floor(log_2 L). The exact one-tag spectrum consists of all heights 0 through H, except that the top height H is missing at
```
L = 2^H + 1,   H>=2;
L = 2^H + 2,   H>=3.
```
In the exceptional cases the maximum is H−1. For example five leaves cannot give height two, but six can, from three singleton types plus one ternary type. Nine and ten leaves cannot give height three, but eight and eleven can.

## Near-minimal rigidity, not just the equality case

Suppose an initial forest has height h>=2 and
```
2^h <= L < 3 * 2^(h-1).
```
Trace a last-step carry back through a newly created factor at every prior step. In the [arity-list rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), only the first step can merge m>2 copies. If its incoming type has s leaves, then the final traced factor has exactly m s 2^(h−1) leaves. The bound on L forces m=2 and s=1. Thus the entire traced chain is all-binary and starts from exactly two singleton types (not merely at least two).

In this rule every type emits at most once, across the whole finite evolution. Induct on type length: an output of a suffix can produce this type at most once. If its initial multiplicity is at least two then they are consumed at the first step and one later arrival cannot start another merger; if its initial multiplicity is one it can only emit when the unique new copy arrives. Therefore the twin at each subsequent all-binary merge must have been parked initially, with initial multiplicity exactly one. This forces exactly one initial copy of each all-binary type of lengths 1,...,h−1 in addition to the two singleton leaves. No longer all-binary type fits in the remaining budget.

The complete description in this near-minimal range is therefore **the minimal height-h binary forest plus an arbitrary forest of types containing a nonbinary arity**. Conversely these additional types never interact with binary-only types, since prepending an arity cannot erase a nonbinary entry; moreover their total leaf count is below 2^(h−1), so they cannot have height h themselves. This classification excludes excess 1 and 2, since a nonbinary type has at least three leaves. It also proves exact rigidity through the entire range, not only at 2^h.

## Full spectrum and the first genuine nonbinary seed on a longest chain

Height zero uses one transitive full tree action; height one uses L singleton types for L>=2. To reach h>=2 with L=2^h use the minimal forest. With excess at least three, use the same forest plus the single type (L−2^h), which is nonbinary and complete. The only uncovered case outside the missing sizes above is h=2, L=6: the initial triple of singletons merges to (3), meets the parked type (3), and then returns (2,3). For h below the largest possible exponent, L−2^h is at least 2^h, so the same simple padding covers every lower height.

More generally the first leaf count permitting a nonbinary **first merger on a traced height-h chain** is exactly 3*2^(h−1). Minimality follows from m>=3 in the leaf budget, and equality is attained by three singleton types and one parked type (3), (2,3), ... of each length through h−1. This distinction matters: an unrelated merger in an independent padding forest is not a carry on the longest chain.

The result is about finite centerless groups in this one-tag class; it does not answer the finite centerful automorphism-loop question.
