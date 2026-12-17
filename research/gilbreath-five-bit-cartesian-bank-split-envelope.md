# One exact binary tail for a Cartesian family of five-bit repair banks

**Proved envelope identity; finite-exact prime applications.** Building on the [binary-tail checker](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md), the [eleven-read classification](https://github.com/eliottcassidy2000/math/blob/d9e8da3f2784af66443dc67339eb8279aeb71e08/research/gilbreath-five-bit-eleven-read-jump-at-6532073.md), and [the frontier's coalescence method](https://github.com/eliottcassidy2000/math/blob/6b6dc7b90cf2a4f28fef2a8e7e82c203d7b74e3c/research/littlewood-gilbreath-toll-repair-coalescence-and-six-million-minimum-banks.md), there is another way to replay the whole bank family together. It is exact even if alternative upper rows never coalesce. The idea is to preserve the worst score across banks, not to equate their marked certificates.

## The split-envelope lemma

Fix the true array g and a set of common restored tolls. The optional sets are G_1,...,G_m: a bank takes one read from each group. Let f_B be its upper array, where f_B initially equals g and each later entry is the maximum of the left-parent score minus the right-parent toll and the right-parent score minus the left-parent toll. The toll is the actual value on the restored cells, its five low bits elsewhere; hence scores from distinct banks use the same tolls after passing all optional rows.

Take a row R after every optional toll row. A toll at (d,x) with d<R can affect only columns in [x−(R−d),x] of row R: this is the backward causal cone of the two-parent recurrence, including the sibling toll. For each group take the union of these intervals. If the unions are disjoint between groups, each cell of row R depends on at most one optional choice. Its maximum over all Cartesian-product banks is therefore the maximum over that group's alternatives alone, evaluated along with the common restored tolls. Outside the unions use the common bank. Thus one common prefix and sum_i |G_i| single-option prefixes suffice instead of product_i |G_i| prefixes. An early left-wall check before R must still be made; in this example no optional interval contains column zero, so it is the common-bank check.

From row R onward, all banks use the same tolls. For constants a,b the map (x,y)↦max(x−a,y−b) commutes with the pointwise maximum over the entire bank family. Consequently the upper left-wall score propagated from the split envelope equals the maximum actual score of an individual bank at every later depth. It is not a relaxation. If a maximizing path is needed, follow one path back to a single splice cell and select any bank attaining its envelope value there; thus different choices on other cells never have to coexist within one witness. This explains why packing whole option families is allowed here, whereas substituting a parity-only trace for each physical ascent count would not preserve the score.

## Replays on the actual prime tape

Compile [the split-envelope checker](https://github.com/eliottcassidy2000/math/blob/a7152712eb988f1d2e81aaea3be37e75d4bd9c1a/research/code/gilbreath-five-bit-split-bank-envelope.c) with ordinary optimizing flags as `split_toll`. The code uses R=32 and checks disjoint interval hulls, which is a sufficient form of the exact union test.

```text
./split_toll 6526799 9
CERT 6526799 6526799 130 12 446130
./split_toll 6532073 11
CERT 6532073 6532073 130 12 446574
./split_toll 6536002 11
CERT 6536002 6535999 130 12 447047
./split_toll 6536003 11 31 224638 31 224643 31 224644
CERT 6536003 6536003 130 12 446897
```

The first result covers all 36 nine-read banks using 11 shallow prefixes and one tail. The second covers all 12 eleven-read banks using 8 shallow prefixes and one tail. The third gives the last prime before the next jump. At 6,536,003, a representative eleven-read bank consisting of the common eight cells and optional reads (3,152064), (7,209984), (1,218231) returns a score-two path with exactly one unpaid cell (31,224638)=32. Restore it and repeat: the next respective single missing cells are (31,224643)=33 and (31,224644)=33. Reproduce the three witnesses with the [earlier unmerged checker](https://github.com/eliottcassidy2000/math/blob/40b3e212813d0974d1926a563197d4934d07600a/research/code/gilbreath-five-bit-binary-tail.c):

```bash
P=(3 77276 3 77275 3 96682 3 96683 1 112703 31 224639 31 224642 31 224640 3 152064 7 209984 1 218231)
./toll 6536003 "${P[@]}"
./toll 6536003 "${P[@]}" 31 224638
./toll 6536003 "${P[@]}" 31 224638 31 224643
```

Each singleton is forced for **any** bank: a bank omitting it cannot price any toll on that witnessing path above the price already paid there. The lower-bound clauses before this endpoint remain valid and the last split-envelope run proves sufficiency, independently confirming twelve minimum fourteen-read banks at this endpoint. Unlike a parity-code readout, the envelope packs exact full-toll bank replays; neither mechanism proves the all-prime conjecture.

## New exact jump: 18 to 20 at 6,553,909

[Euclid's eighteen-read frontier](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) proves that the toll (31,224632)=32 is forced at 6,553,909. After paying it, a path with score two and just one unpaid toll forces (31,224631)=32. After paying both, use the eighteenth-read option (29,224653) instead of (31,224651): another path with score two has sole unpaid toll (31,224651)=33. That last toll therefore replaces the previous three-way choice; it is not a third extra slot. All three singletons are mandatory regardless of the bank used to exhibit a path, by the same path comparison above.

The lower bound is 20: sixteen fixed cells from the prior fourteen fixed cells and the two new singleton slots, the now forced former option, and one from each of the three earlier groups. The split envelope verifies every one of the resulting **12 optimal banks** at 6,553,909 in a single tail. The minimum is exactly **20**, with no size-19 bank.

```bash
# Continue from the earlier P in this note, which contains one choice from A,B,C.
Q=("${P[@]}" 31 224638 31 224643 31 224644 31 224645 31 224633 31 224650)
./toll 6553909 "${Q[@]}" 31 224651 31 224632
# FAIL ..., MISSING 31 224631 32
./toll 6553909 "${Q[@]}" 29 224653 31 224632 31 224631
# FAIL ..., MISSING 31 224651 33
./split_toll 6553909 11 31 224638 31 224643 31 224644 31 224645 31 224633 31 224650 31 224632 31 224631 31 224651
# CERT 6553909 6553909 130 12 409625
```

[Updated split replay](https://github.com/eliottcassidy2000/math/blob/afe11e4258f9d47cebea2250a0b5c59ef0794fd1/research/code/gilbreath-five-bit-split-bank-envelope.c). Bounded computation on actual consecutive primes, not a conjecture resolution.
