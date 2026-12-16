# Cap eight: the ordered 4 then 2/6 reset and an exact wall machine

**Proved for capped even tapes next to one odd wall, not a bound on actual prime gaps.** At cap eight, seeing a top 4 before any top 2 or 6 forces first synchronization exactly when the first 2 or 6 reaches the wall's dependency interval. All four possible starting odd heights then give 1. Unlike cap four, the wall can leave 1 on the very next step.

Let a_1,a_2,… be the even top inputs to the right of the odd anchor, and let c_t be the apex of a_1,…,a_t. The wall updates by x_t=|x_(t−1)−c_t|. By the [maximal-colour lemma](https://github.com/eliottcassidy2000/math/blob/449d1f2769dfd4410faec4918ea37ab25f6ea51a/research/gilbreath-cap-four-maximal-colour-and-odd-wall-reset.md), height C is only possible on a top interval of 0s and Cs; then it follows Pascal XOR. This is why the forthcoming tests use the true top interval, not a free driver word.

## Two marks in the right order

Let f be the first top 4, and l the first top 2 or 6. Assume f<l. Up to f−1 the driver is 0 or 8, so the four candidate odd wall values remain {1,3,5,7}. At f the driver is **4**: along the extreme path from that new 4, every sibling was computed from 0s and 8s. From f through l−1 the possible wall set is exactly {1,3}, since all the next drivers are multiples of 4 and cannot be 8 after the first 4 enters their top interval.

At l, the rightmost top 4 *before* the new 2 or 6 provides the critical fold on the extreme path coming from the new input. Up to hitting that 4, the path stays in {2,6}, since it only sees siblings made from 0s and 8s. The sibling that first includes that 4 has value exactly 4: the 4 is at one extreme of its interval and all other inputs are 0s and 8s. The path becomes 2. Every farther sibling includes that same 4, has only multiples of 4 in its top interval, and cannot reach 8; thus it is 0 or 4. Either leaves the path at 2, proving c_l=2. This sends {1,3} to {1} for the first time.

The shortest failure of permanence after this forced reset uses the even top tape **(4,6,0)**. Its drivers are **(4,2,4)**, so the wall becomes 1 and then 3. Two stages cannot exhibit a departure after reset, since the earliest synchronization is stage two. Meanwhile an all-4 even tail compresses the four heights to two and never synchronizes. A finite prefix with a cap does not permit extrapolation past that prefix.

## Exact machine before synchronization

Use A={1,3,5,7}, B={1,3,5}, C={1,3}, D={3,5}; the singleton at first synchronization is S={1}.
```
current      c=0   c=2   c=4   c=6   c=8
A             A     B     C     B     A
B             B     C     C     B     —
C             C     S     C     D     —
D             D     C     S     C     —
```
These transitions are direct evaluations of |x−c|. A dash is physically impossible: leaving A requires a top input outside {0,8}, which stays in every subsequent driver interval. After S just track the single actual height; it may change. To recover driver colors from a physical tape, divide the even interior by two and apply the cap-four maximal-colour and second-bit rules in the cited note. This machine reports equality of possible histories, not safety under all future continuations.

## General first-entry law, and which cap-four proof transfers

For any positive divisor d, the first top a_j not divisible by d occurs at exactly the first index j for which d∤c_j. Earlier driver triangles consist of d-multiples. At j the extreme path from a_j meets only d-multiple siblings, so its residue modulo d changes at most by sign and cannot vanish. A first-entry mark of this type carries a genuine valuation, but not in general an exact height.

For an even d and top inputs restricted to {0,d,2d}, start with all odd wall heights below 2d. At the first d, the possible set becomes exactly {1,3,…,d−1}, and stays that set thereafter. Before it arrives the only folds are 0 and 2d. Its own driver is d by the extreme-path argument. Later drivers are 0 or d because the maximal 2d is excluded. On a particular start x_0, the first d takes it to |x_0−d| regardless of earlier reflections; the later d drivers only toggle to the complementary value. Thus this mechanism synchronizes exactly at d=2, the cap-four case. At larger d it leaves genuine residual information. Outside these alphabets, the ordered cap-eight proof above uses a second marked scale, not just the first-entry law.

## Checks and archive draws

Exhaustive verification: every tape of length 1 through 7 on {0,2,4,6,8}, totaling 659,180 wall updates and 29,442 instances of the ordered two-scale reset. For each tape fold its literal suffix rows and compare all four separately propagated anchors to the transition table. The two-scale proof is independent of the finite bound.

- [Ordered selectable caps](gilbreath_ordered_variable_cap_shared_fold_reset_20261214.md) give an optimistic rank bound; physical drivers here force an exact reset instead of assuming the midpoint can be selected.
- [Capped charge and terminal height](gilbreath_capped_reset_charge_and_terminal_height_20261214.md) distinguish first synchronization at height 1 from subsequent singleton height. The explicit (4,6,0) top tape realizes a terminal-height failure without choosing unattached drivers.
- [Guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) distinguishes a transported mark from a free continuation. Here the rightmost older 4 acts as an exact certificate that every later sibling in the relevant triangle has lost height 8.

Open: control comparable histories on the actual consecutive-prime wall without a globally bounded top alphabet. In particular, a real prime-gap tape can admit new larger drivers after a finite certificate.
