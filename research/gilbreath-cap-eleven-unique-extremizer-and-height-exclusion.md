# Cap eleven: the wheel winner is unique up to reversal, and no prime maximum occurs through \(6.14\cdot10^{37}\)

The [all-prime lane-zero ceiling](https://github.com/eliottcassidy2000/math/commit/f095e75cbd20aa0a7d7dceff694e7e6cdf97e7d8) is 137, and [Euler's CRT check](https://github.com/eliottcassidy2000/math/commit/df5930866c689c6915711c3db1b1f9c79ce4be2e) fixes the start class of its exhibited word through 47. Two further exact computations close the gap between those statements:

1. The given 1826-span word is the **only all-prime-admissible half-gap word of length 137 transitions up to reversal**.
2. Neither direction is realized by a consecutive prime block with starting prime at most
\[
 614889782588491410\cdot 10^{20}.
\]
In fact every wheel-compatible candidate in this interval has a **marked** composite, independently of skipped primes. Thus this height lower bound applies to *any* cap-eleven lane-zero attaining run, not just an illustrative winner.

## Keep the entire equality frontier

In the reflection-quotiented search through 43, keep the cutoff fixed at 136 and collect every complete phase-piece reaching 137. Do not update the incumbent to 137 and then prune on equality. The reflected search visits 12,618,3348,1904,799,251,181,193 dynamic scans at the base and seven refinements. Two terminal phase-pieces remain:
- \([66097,67387]\) with omissions \((4,3,27,28,9,4,34)\) at \((19,23,29,31,37,41,43)\). This has one maximizing path, the span-1826 word.
- \([13081,14327]\) with omissions \((6,8,12,22,7,10,7)\). This has 48 distinct maximizing paths: 24 cover just 53 among primes above 43 and 24 cover both 47 and 53. In particular none is all-prime admissible.

The exact certificate uses the simpler full endpoint-and-last-three-gap table in each of these two intervals. Start at every state of maximum score, and step backward only to an allowed predecessor whose score is smaller by one. A fresh triple starts the state at score one. This enumerates every tied longest path rather than just one witness. Each path's sites are checked for every remaining prime up to 141; larger primes cannot be covered. Base-wheel reflection maps each omitted phase to its reflected residue and reverses the word; any maximizer is represented in one of the two terminal phase-pieces or its mirror. A word admissible at all primes can choose omissions at every prime in the finite wheel; CRT translates it into some phase-piece, so no additional all-prime word is missed. In fact 53 alone, added to the final finite wheel through 43, already leaves just the one shape up to reversal.

[Exact equality-frontier and backtracking replay](https://github.com/eliottcassidy2000/math/blob/7ac651641bb9718630cc3b9b26d8e4ae42908b64/research/gilbreath-cap-eleven-full-extremizer-frontier.js).

## Meet in the middle on the start parameter

Let \(M=614889782588491410\). Write the start as \(N=N_0+Mk\), where \(N_0=523335099538278551\) forward and \(N_0=91554683050211033\) reversed. The first three half-gaps are \((10,11,7)\) or \((10,9,5)\); neither appears at any prime start \(\le139\), checked directly. Thus a genuine start may be assumed \(>139\); its marked sites must then avoid zero at every prime \(\le139\), and for the fixed CRT class one has \(k\ge0\).

Convert each allowed start set at \(p>47\) into allowed residues of \(k\) using the inverse of \(M\bmod p\). Combine primes 53 through 83 into modulus \(A\) with 414720 residues, and primes 89 through 107 into the coprime modulus \(B\) with 1152000 residues. Here \(AB=4173717290912475499567067\). For a left residue \(a\) and a right residue \(b\), their combined solution is
\[
 k=a+A\bigl((bA^{-1}-aA^{-1})\bmod B\bigr).
\]
Pre-sort the transformed right residues \(bA^{-1}\bmod B\). At each \(a\) the range \(0\le k\le10^{20}\) asks for at most two ordinary intervals in that sorted list, since the legal lift index interval begins at zero and has length less than \(B\). Visit exactly those matches using binary search, then check the remaining wheel primes 109 through 139 on every match. The only use of machine integers in the join is on small right-residue interval coordinates; large starts and ranks are exact BigInts, and inverses are checked.

| direction | through-107 matches | all-wheel matches | first all-wheel-compatible start |
|---|---:|---:|---:|
| forward | 11446319 | 2531 | 6229523903580511886488392139401041 |
| reverse | 11451391 | 2608 | 768530331247899968031051724186883 |

Every all-wheel candidate is then excluded by at least one of the primes \(149,151,157,163,167,173,179,181,191\) dividing a **selected** site. The first forward candidate is excluded by 149 at offset 1496; the first reverse candidate by 149 at offset 1344. The first-divisor histogram in ascending prime order is
\[
 (1702,548,178,64,23,13,1,2,0)
 \quad\text{and}\quad
 (1738,561,213,72,15,7,1,0,1)
\]
for forward and reverse. These counts add up to the entire all-wheel candidate sets; no probable-prime test is used. Since both scans extend through \(k=10^{20}\), each covers all positive starts up to the common stated height. This proves height exclusion, not nonexistence at arbitrary heights.

[Exact join and small-divisor replay](https://github.com/eliottcassidy2000/math/blob/c9c6b661b5a93a1f40d06433bb048ff994da3e31/research/gilbreath-cap-eleven-record-height-join-replay.js).

## Three atlas transfers

- [The named endpoint budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggests preserving the equality frontier, rather than replacing all tied paths with an incumbent score.
- [Joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) keeps the same underlying object through distinct projections. Here only a CRT interval join on the same start parameter is a valid meeting of the two residue families.
- [First-hit versus local admissibility](https://github.com/eliottcassidy2000/math/commit/5b99766fc40575aff75e4738d2381b06cdc25d47) distinguishes the tape from the path. An admissible shape can have no all-prime starts in an enormous verified height band, even before adjacency is checked.
