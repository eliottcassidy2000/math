# The one-tag tower spectrum: two missing padding sizes

Use the [parallel arity-list carry rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), with all leaves carrying the same symmetric tag. The size of an initial list is the product of its entries, and the empty list has size one. The [minimum-leaf rigidity note](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) allows a second tag for padding. Without that extra tag, the exact attainable leaf counts L at height h are:

- h=0: every L≥1.
- h=1: every L≥2.
- h=2: L=4 and every L≥6 (5 is impossible).
- h≥3: L=2^h and every L≥2^h+3 (both 2^h+1 and 2^h+2 are impossible).

More strongly, in the band 2^h≤L<3·2^(h−1) all height-h initial multisets are precisely the minimum binary multiset together with arbitrary padding whose types are not all-binary lists (the empty list counts as all-binary).

## The binary ancestor chain is forced below the ternary threshold

Follow a merge at step h backward through the copy just created at each preceding step. After step one all mergers are binary. If the first step of this lineage has arity m, the last block has exactly m·2^(h−1) leaves, because each merge groups identical types of equal leaf size. Thus below 3·2^(h−1) the lineage is binary from the start. For each j=1,…,h−1 the other input to its step-(j+1) merger must be the unique parked copy of (2)^j: the type can be newly created at most once, from the merger of the unique productive suffix, as in the rigidity proof. The same argument requires exactly two singleton leaves initially. An extra initial copy of any of these named all-binary types is impossible: it would merge away at step one instead of being parked. All higher pure binary types exceed the padding budget.

Conversely arbitrary non-binary padding of weight r=L−2^h in this band works. Every descendant of a non-binary type retains that suffix and never interacts with the all-binary lineage. The padding weighs r<2^(h−1), so it cannot attain height h on its own. This proves the multiset characterization.

## Count the near-minimal multisets

Let a(n) be the number of ordered factorizations of n into integers ≥2 (set a(1)=1 for the empty list). Thus a(n)=Σ_(d|n,d≥2) a(n/d). Put b(n)=a(n)−1 if n is a power of two, and b(n)=a(n) otherwise. The coefficient of z^r in the formal Euler product

    ∏_(n≥1) (1−z^n)^(-b(n))

counts exactly the one-tag height-h multisets at L=2^h+r for 0≤r<2^(h−1). Each allowed type is a separately repeatable padding object. In particular the first four coefficients are 1,0,0,1: at weight three the only padding is the type (3). No second tag is needed after that.

For every larger excess r≥3 (even outside the counting band), the single initial type (r) is inert, since its non-binary core never collides with pure binary types; it realizes height h. For h=2 the missing excess two sits exactly at the ternary threshold, and three singletons together with one type (3) give height two on six leaves. For h≥3 the two small excesses both fall strictly below the ternary threshold. Finally, L singletons merge to height one when L≥2, and one type of size L gives height zero. A genuine ternary start on a height-h lineage first becomes possible at 3·2^(h−1), realized by three singletons with one parked copy of (3), (2,3), …, (2^(h−2),3) (the leading notation denotes a string of 2s; for h=1 the parked list is empty).

The gap is a single-tag collision of types, not a restriction on arbitrary automorphism towers.

## Exact census throughout the top-height band

The same idea counts every height-h multiset for 2^h≤L<2^(h+1), not just the subcritical part. Put

    B_m(z)= ∏_(n≥1) (1−z^n)^(-a(n)+1[n=1 or n=m·2^j for some j≥0]),   m=2,3.

The count is exactly

    [z^L] (z^(2^h) B_2(z) + z^(3·2^(h−1)) B_3(z)).

A step-h merger has a chain starting from m copies of some type t and weighs m·size(t)·2^(h−1). In this band m·size(t)<4, so t must be empty and m can only be 2 or 3. After m singletons merge, each subsequent step needs one parked copy of the next pure chain type: (m), (2,m), and so on through (2^(h−2),m). The necessary multiplicities (exactly m singletons, exactly one of each parked type) are also sufficient. Indeed the parked type has no other productive source than the unique predecessor on this chain, so no unrelated initial type can make it collide earlier. The residual weight is less than 2^h; all further excluded chain types already exceed that weight. Remove one type at each excluded size (the empty type and one named arity list at each m·2^j), leaving all other factorizations, even when they have the same size. The two families are disjoint because the singleton multiplicities differ. No height h+1 can occur below 2^(h+1), so no further exclusion is needed.

For example at h=3 the exact top-height counts for L=8,…,15 are 1,0,0,1,2,1,5,2. The factor counts the full data of arity types, not merely integer partitions of leaf sizes.
