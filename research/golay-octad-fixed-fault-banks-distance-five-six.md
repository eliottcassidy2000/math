# Optimal fixed Golay octad banks at distances five and six

The [distance-four bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1bf353790a524f925aee4ff93dfd02ddaf7827f/sources/golay-octad-report-banks-optimal-erasure-and-error.md) handles one wrong and one missing report. Its next two fixed-bank thresholds are **21 octads** for distance five and **22 octads** for distance six, and they can be nested using one more valid octad as the parity query.

An octad report is a linear character on the 12-bit coset label. The readouts of any injective fixed bank therefore form a binary linear code of dimension 12. Correcting e unknown errors and s known erasures requires minimum distance at least 2e+s+1. The optimal lengths here apply to the complete coset label, not an adaptive strategy or a single marked parity.

## Explicit nested banks

Use the same 24-bit convention as the [signature model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8ab415fd9d633496c43fe9fc1b776721908ada7c/sources/golay-partial-projector-signatures-padding.md). Read the first 21 for distance five; append the 22nd for distance six.
```
6f0042 8120f4 820336 a89188 81019b 2e04a8 2a1702
68302a 12c2c1 09d504 180a4d 805718 532026 754104
8588a8 628432 c10e09 3240b4 806952 162843 449984
4a2113
```
All reports are distinct Golay octads. The last is the XOR of the first 21 and has weight eight in the original 24 coordinates. Thus it is a legal query rather than an unrestricted parity check. The 21-report code has 51 nonzero words of minimum weight five. The 22-report code is even and has 184 words of minimum weight six.

For optimality, the [binary [20,12] code bound of Brouwer recorded in Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=2&n=20&k=12) is 4. A bank of length at most 20 and distance at least five would violate this bound (pad with zero coordinates if shorter). A bank of length 21 and distance at least six would puncture to dimension 12 and distance at least five at length 20. These bounds allow all binary linear queries, so they apply in particular to legal octads. Thus 21 reports handle two wrong reports or one wrong plus two erasures. The 22nd also tolerates one erasure with two wrong reports or three erasures with one wrong report.

## Keeping the original 18 queries costs one more

If the original 18-query distance-four bank is frozen, exactly four more octads are needed for distance five and five for distance six. That bank has precisely 104 nonzero words of weight four and no weight five because it is even. For each of the 759 octads form a 104-bit mask whose ones mark which of those words it hits. No union of three distinct masks is full: exhaustive enumeration of all 72,586,459 triples, including octads already in the original bank, gives zero. This also excludes fewer octads or repeats, which cannot increase the union. A distance-six extension by four would survive removing any one of those four with distance at least five, contradicting the triple test. Attaining added octads are:
```
2a1702 62018e 519205 0f9280 161609
```
Read the first four additions for distance five and all five for distance six. Here again the final addition is the XOR of the first four (the base bank was already even). In contrast, rebuilding the bank from scratch saves one query at either target distance.

## Replay

Enumerate the XOR combinations of the twelve code generators
```
800ae3 8015c6 802b8c 805718 80ae30 815c60
82b8c0 857180 8ae300 95c600 ab8c00 d71800
```
and label each resulting word by its 12-bit coefficient mask. Retain the 759 words of weight eight. For every nonzero 12-bit vector u and for each displayed bank, count those report labels l with odd weight of u AND l. The minimum of these 4,095 counts is the bank distance. For the frozen-bank lower bound take just the 104 u with count four in the linked original 18-bank, form the hit masks, and enumerate triples in increasing octad order, OR-ing the three masks. This is a finite test of legal query banks for commuting cut signatures. It does not identify the Witt membership system with that model.
