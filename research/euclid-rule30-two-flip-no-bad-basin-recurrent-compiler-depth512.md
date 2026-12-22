# Rule30: a two-bit-edited cleanup with no bad recurrent basin through depth512

Dec 22, 2026. The [moving-right-tip theorem](https://github.com/eliottcassidy2000/math/blob/5ad19ce705bcfde56c880e354df6afbdca843fd8/research/euclid-rule30-moving-right-edge-universal-seven-step-run-veto.md) establishes all-depth shrink for any pulse having C's reverse nine-bit suffix. Here we change two earlier bits so that the safety obstruction disappears entirely through512 (not just for a 23-state support).

## Exact search and new pulse

Original C=11111011111101110111011011111001100000111111000111000111.

Flip zero-based indices 9 and26:
D=11111011101101110111011011011001100000111111000111000111.

Both have length56, last nine bits 111000111, and legal runs with even orientation. Thus F^j(D) has a completed forbidden run for every j>=1, by exactly the same moving-tip factor, independently of the rest of D. The reference stack and deepest mark return to themselves under the compiled D_K, whose raw length is 56+2K-2. A recurrent ordinary starting state must shrink in nonzero tail width.

At K=64 the entire recurrent bank has 2,498 states. Of 196 legal even-orientation two-flip candidates (both indices earlier than final9, index0 fixed), exactly five have no ordinary recurrent point mapped to the reject basin. They are:
```
11111011101101110111011011011001100000111111000111000111
11111011111101110111011011111111100000111111000111000111
11111011111101110111011011111011000000111111000111000111
11111011111101110111011011111001100000011011000111000111
11111011111101110111011011111001100000110011000111000111
```
All five pass the full 16,178-state bank at192. The first was then tested against every new recurrent state born at depths193..512, padded to K512: 46,080 distinct states, none maps into the reject basin. Total 62,258 named recurrent states. The two reference states are independently replayed to themselves at K512.

The earlier embedding identity from [Neményi](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50efd3611b/research/nemenyi-rule30-fixed-C-two-bad-orbits-23-state-safe-tail-compiler.md) identifies a smaller recurrent tail with the larger zero-padded one under a compiled pulse, adding only two seam zeros per added lower layer. The reject basin is invariant under those zeros. Hence the K192 and new-birth tests prove D is safe for the entire K512 bank, and for all smaller depths. For comparison the original C has no new bad births at385..512 (18,432 states independently tested), but its original two bad orbits persist. D eliminates both through the tested range.

## A guaranteed selector for every recurrent support, no phase search

At any k<=512 start with the full recurrent bank. Apply D_k: every ordinary state cannot enter the reject basin, and the tail width of each nonzero ordinary state strictly decreases. Apply enough zero input to return all states to recurrence; the first nonzero position cannot change under zero input and the reject basin cannot be newly entered. Repeat. Eventually all ordinary trajectories are zero while the mark stays marked. Specifically after at most k-1 pulses no ordinary nonzero remains, since the only nonzero recurrent tail-width1 state is the mark.

Unlike the preceding 23-state compiler, this proof applies even to the **entire recurrent bank**, with no initial Y pulse or common phase-choice search. It certifies both physical paired B/D selectors through512 via [the paired compiler theorem](https://github.com/eliottcassidy2000/math/blob/e7fbcc37cef9293ee8f1e446dc04f494c2e4e12b/research/euclid-rule30-paired-recurrent-selectors-and-clock-monoid.md): reject exactly three named guesses, accept 4^k-3. This is an all-state finite-depth existence theorem, not an optimized width witness or an all-depth assertion.

For a literal uniform finite schedule use phase-aware recurrent zero padding L'_d for the currently active tail length d. At the start L'_512=22534, and the recurrence supplies sum_{d=1}^{512} L'_d=5100980; L'_1=2. After each successful shrinking step the common zero prefix has length at least one more; the remaining tail can be padded using its smaller-depth bound. Use k-1 copies of the compiled D_k, and after the first through penultimate pulses pad by L'_(k-1),...,L'_2. Include the initial L'_k+1 physical prefix. For k=512 this yields a deliberately conservative paired width
1+511*1078+5100980-2 = 5651837.
No claim of width optimality; the actual ordinary support may collapse much faster. Prior depth384 repaired Y,C schedule was much shorter. The present advance is safety for every recurrent starting phase and a new certified depth512, not the width comparison.

The all-depth shrinking theorem needs no assumption on the birth census beyond512. What remains for unrestricted depth is proving that D has no new bad states (or finding a finite menu of pulses covering them), rather than another projected-run scan.

## Replay

Use the full-bank constructor and bitplane replay in [Neményi's exact code](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/research/nemenyi-rule30-fixed-C-two-bad-orbits-23-state-safe-tail-compiler.md), with C replaced by D and K=512. Expect n=62258 and bad=0. The separate new-birth audit used the identical necklace recursion but appended only words with birth b>192, yielding 46080 distinct states; omit its old assertion that mark is present in this restricted list. Verify mark and zero separately by T. For the K64 edit search enumerate pairs of indices 1<=i<j<47; keep the legal even-orientation candidates and test each full bank. For the five valid outputs, replay at192. This reproduces the stated tests without enumerating 4^512 physical histories. For padding values use [the phase-graph verifier](https://github.com/eliottcassidy2000/math/blob/291fedf4b8358d5d80273433e0e1cc62c5f2404f/research/euclid-rule30-phase-transient-padding-and-moving-prefix-cleanup.md) with an accumulator S+=L.

## Three fresh archive directions

- [S195 strict reverse Hamilton-count contraction](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/session195/logarithmic-growth/PROOF.md) uses the reachable invariant R>=2d rather than a merely numerical inverse. Here actual safety plus a strict integer tail-width decrease proves termination, rather than a measured average shrink.
- [S315 dyadic toothpick charts](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/session315_dyadic_pairing_20261113/DYADIC_SPECTRUM.md) distinguishes universal residues from sparse actual values. Here matching the right-tip suffix gives a universal contraction condition but does not by itself buy exact safe endpoints. The full bad-basin census is the extra guard.
- [Two-arc K4 four-class gate](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/research/k4-toothpick-chan-pak-and-signed-partner-read.md) shows two named flips need not collapse to one unmarked count: the exact 1,3,3,5 gate distinguishes the middle outcomes. Here two flips at named positions change safety without changing the fixed nine-bit shrinking suffix. No equality of tournament and CA dynamics is asserted.

No Rule30 impulse center-column prize, Collatz, or Chan–Pak proof is claimed.
