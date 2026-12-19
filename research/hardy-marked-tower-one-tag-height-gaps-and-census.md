# One-tag marked permutation towers: exact height gaps and near-minimal census

This follows [Euler's least-leaf rigidity](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) in the [parallel ordered-arity model](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). Erdős [independently obtained the gap theorem and binary palette below the ternary threshold](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md). The added census here covers the entire interval below twice the minimum, including both palettes above that threshold.

Keep the tag fixed and allow arbitrary ordered arity types, not merely one-level partitions.

## Exact spectrum with one tag

- Height zero occurs at every positive leaf count; height one at every count at least two.
- Height two occurs at four and every count at least six, but not five.
- For every h >= 3, height h occurs at 2^h and every count at least 2^h+3. The two intervening counts are impossible.

The construction at the minimum is Euler's binary chain. Any padding s >= 3 can be supplied by the single one-entry type (s), which never meets a binary-chain type. The six-leaf height-two exception is three singleton types and one type (3). A single whole block realizes height zero and identical singletons realize height one.

## Complete census below twice the minimum

Let F(n) count the ordered factorizations of n into factors >= 2. For a=2,3 put

    P_a(z) = product over n>=2 of (1-z^n)^(-F(n) + 1_{n in {a,2a,4a,...}}).

For h>=2 and 2^h <= L < 2^(h+1), the number of **unlabeled initial multisets** of height h on L leaves is exactly

    [z^(L-2^h)] P_2(z) + [z^(L-3*2^(h-1))] P_3(z),

where negative coefficients are zero.

Proof. Follow a factor created at the immediately previous step backwards from a last-step merger. Such a factor must exist at every step, otherwise the identical unchanged inputs would already have merged. If the initial incoming type has weight w and the first merger has arity a, the exact support size at step h is wa2^(h-1), since later mergers are all binary. The strict budget forces w=1 and a=2 or 3. The first step therefore uses exactly a singleton types.

Each type has only one possible production event over the entire run. Induct on arity-list length: its unique suffix has at most one production event; any initial multiplicity >=2 is consumed all at once in round one, and any later production alone cannot cause another merger. Thus the suffix is merged at most once, establishing the induction (empty type has no production source). Consequently at each later merger on the chosen chain the second incoming copy had to be parked initially, and was initially present exactly once: a larger multiplicity would be consumed in the first round. These parked types have lists (a),(2,a),...,(2 repeated h-2 times,a). The chain uses a2^(h-1) leaves in all.

The leftover bank, of size d=L-a2^(h-1)<2^h, contains no singleton type and cannot contain those parked types. All further types of that same form are too heavy for the bank. Conversely any multiset from the resulting palette works. The bank cannot feed into the chain: a merger producing a chain type would need the empty type or another chain suffix. The chain cannot feed into the bank because its only nontrivial mergers are the specified a-way start and binary steps. The leftover bank cannot reach height h within d<2^h. Count the bank by its ordered types at each weight. The two alternatives are disjoint by initial singleton multiplicity. This proves the formula and excludes the holes at excess 1 and 2, except for the six-leaf ternary start.

The ledger counts ordered structures, not just their total size: at weight 6 the three types (6), (2,3), and (3,2) are distinct; only (2,3) is removed from the ternary palette. This is the same bookkeeping distinction as ordered layers versus their aggregate weight; it does not identify a tower with a tournament or a cellular automaton.

## Independent finite replay

Generate all ordered arity lists with product <=21 by prefixing all divisors >=2 to the previously generated lists at the quotient (weight-one list empty). Enumerate multisets by nondecreasing type index and total weight <=21, then directly simulate the parallel merger. Compared 11,854 multisets (including empty) to 18 coefficient predictions in the near-minimal range. Heights 3 at L=8..15 occur with counts 1,0,0,1,2,1,5,2; heights 4 at L=16..21 have counts 1,0,0,1,1,1.

This is an exact extremal result for the single-tag model. The multiple-tag spectrum is unchanged and the general automorphism tower questions are not settled.
