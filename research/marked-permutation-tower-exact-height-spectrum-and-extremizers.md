# Exact tower-height spectrum for a given number of marked leaves

Use the [parallel arity-list carry rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). It gives a stronger finite-size statement than the bound floor(log₂ L): **every height 1 through floor(log₂ L) occurs at every L≥2**, whereas height zero occurs for all L, and the least-leaf extremizer at height h≥1 is unique as a multiset of initial arity types.

The unique 2^h-leaf height-h multiset is
```
∅, ∅, (2), (2,2), …, (2,…,2) of length h−1
```
(or just the two empty types at h=1). Here equality is up to relabeling leaves and ordering whole blocks, with one fixed symmetric leaf tag. In particular a construction achieving height h on the minimum number of leaves cannot use a ternary merge anywhere.

## Proof of minimality and rigidity

A merger at step h≥2 requires at least one incoming copy created at step h−1, or else those equal types would already have merged. Follow one such copy back one step at a time. Its support at least doubles at each merge. A step-h merge therefore uses at least 2^h leaves. When equality holds, it uses all leaves; all merges on this chosen ancestral path are binary, and the first merger is two singleton leaves. Its evolving type after step j is (2,…,2) of length j.

For a merge at step j≥2, the other incoming type is a copy parked at the initial stage. Indeed there is exactly one productive source for that type: the multiset of identical copies of its unique arity suffix. That suffix merger can occur at most once across the whole evolution. To see this, a type initially with multiplicity greater than one is entirely consumed at the first step and can be produced from its shorter suffix at most once; if newly produced alone it cannot merge again. If initially present once, it can merge only when the unique produced copy joins it. Induct on the arity-list length, beginning with the empty list, which has no source. Thus the other incoming copy must initially have type (2)^j at the j+1 merger. Equality in leaf count leaves no extra blocks. This proves uniqueness.

## Realize every larger leaf count without spoiling the height

For L=2^h take that minimal construction. If L>2^h and h≥2 with L−2^h≥3, append the single one-entry type (L−2^h), which cannot collide with binary-only types when its entry is ≥3. At excess one or two, instead keep the h-stage active tower on exactly 2^h binary leaves and put the excess in a *different alternating-simple leaf tag*: use one additional complete tagged block on the extra leaves. Its intrinsic simple type distinguishes it from the binary bank and it is already complete, so it does not change the height. The same tagged padding also handles h=1, and works at every excess. Height zero is obtained using one full rooted action on L leaves (the single type (L) if L≥2, the empty type otherwise).

The minimum-leaf rigidity claim applies to a single fixed tag. The all-L realization permits extra distinct tags for padding; it does not claim that all intermediate heights occur for all L in the one-tag class. This is a finite centerless construction, not a loop for the arbitrary finite automorphism problem.