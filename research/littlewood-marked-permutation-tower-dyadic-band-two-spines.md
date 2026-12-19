# Both minimal carry spines in the top dyadic height band

The [one-tag spectrum and first padding band](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md) leave the upper half of the interval from 2^h to 2^(h+1). In the whole band 2^h≤L<2^(h+1), for h≥2, every height-h multiset belongs to exactly one of the following classes:

* Binary spine: two singleton types and one type (2)^j for each 1≤j≤h−1, plus arbitrary padding with no all-binary type (including no empty type).
* Ternary spine: three singleton types and one type (2)^j(3) for each 0≤j≤h−2, plus arbitrary padding with no empty type and no type (2)^j(3).

The bases have weights 2^h and 3·2^(h−1), respectively. Thus the ternary option switches on exactly halfway across the band, even though the maximal height does not increase there. Its padding may include types (2)^j with j≥1, which the binary class excludes.

## Proof

Any last-stage merger contains an ancestry with a merger at each step. Every step after the first is binary, by [the exact carry rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). Since the size along that path is below 2^(h+1), its first merged factor must have weight two or three. It is therefore produced by merging exactly two or three singleton types, respectively. The same unique-suffix proof as in [minimum rigidity](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) forces every other incoming copy on the path to be an initially parked singleton of the corresponding type. An extra initial copy of such a type would cause all its original copies to merge at the first step; it would not remain parked. Larger members of that core exceed the excess budget. Thus necessity follows, and the singleton multiplicity distinguishes the classes.

For sufficiency, after the first step all carrying is binary, so no padding outside the spine's core can reach it. At the first step no padding group can create a spine type: the immediate suffix of each spine type is another excluded type, or the empty type used by the named first merger. The spine therefore completes exactly at h. Independently the padding carries on fewer than 2^h sites and cannot create a height-h competitor. These are exact statements for the marked finite centerless construction, not for arbitrary automorphism towers.

## Counting corollary

Let R(z) be the Euler product over all nonempty arity lists, giving each type t a factor (1−z^weight(t))^-1. On the stated band the coefficient at z^L of the following sum counts the height-h multisets:

    z^(2^h) · R(z) ∏_(j≥1)(1−z^(2^j))
    + z^(3·2^(h−1)) · R(z) ∏_(j≥0)(1−z^(3·2^j)).

In particular the new ternary contribution at its first two excesses is 1 and 0, respectively. At excess two it is 1, from a single type (2); its three singleton sites do not prevent an independent binary mark from being parked.
