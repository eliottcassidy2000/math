# Golay commuting-cut reports: sharp fault thresholds using only octads

[Hardy's Golay model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8ab415fd9d633496c43fe9fc1b776721908ada7c/sources/golay-partial-projector-signatures-padding.md) exhibits 4,096 local coset labels, indistinguishable by all reports of size at most seven. At size eight a useful report on a dual octad supplies exactly one bit: the coset's parity on that octad. This remains the case if the *whole* joint histogram is returned: all fibres have the same size, so the two parity classes are the only two possible valid histograms on that support. An unusable report can be erased, and a wrong answer can replace one valid histogram by the other. Here are the optimal worst-case numbers of reports (size ≤8):
```
  no faults:                        12
  one known erasure:                13
  one wrong report or two erasures: 17
  one wrong + one erasure,
      or three erasures:            18
```
The exhibited banks are fixed and use distinct octads. Lower bounds with a wrong report, or only one erasure, also hold for adaptive binary-report queries of bounded worst-case length.

## Certificates

Use Hardy's 12 independent generator octads as the original basis with mask order
```
800ae3 8015c6 802b8c 805718 80ae30 815c60
82b8c0 857180 8ae300 95c600 ab8c00 d71800
```
A coefficient index is an integer whose bit j selects generator j, starting at the low bit. For one erasure use the basis with indices
```
1410 1919 116 656 4 2591 2023 3296 143 3935 166 1411
```
plus their XOR 3056. All 13 masks are octads. The 12 indices span, so their response has one full parity check. Deleting any one preserves recovery.

For one wrong report (or two erasures), use the original twelve plus indices
```
1788 543 4032 2641 486 .
```
The parity check H has an identity block on these five appended bits, and its first twelve columns are the coefficient patterns of the appended tests. In decimal the full columns, low bit first, are
```
10 18 19 3 11 17 29 21 20 15 5 12 | 1 2 4 8 16 .
```
They are distinct and nonzero; syndrome zero is no error, and a nonzero valid single-error syndrome locates the flipped report. Equivalently distance is at least three, and the same bank tolerates two erasures.

For one wrong report plus one erasure (or three erasures), use the original twelve plus indices
```
894 493 1307 3536 2719 3896 .
```
The parity columns are
```
22 21 19 55 61 35 11 26 47 49 44 56 | 1 2 4 8 16 32 .
```
They are distinct, nonzero and of odd binary weight. Hence no three sum to zero; the distance is at least four. At the one erased column, simply try each filling and accept a word at distance at most one in the remaining positions. Uniqueness follows because two candidate words would differ in at most three positions including the erased position.

## Lower bounds and replay

With e erasures at predetermined query positions, at most one binary bit is delivered per other query. Distinguishing all 2^12 cosets forces at least 12+e queries. With one wrong report and n binary replies, each true coset has at least n+1 disjoint possible answer transcripts (honest, or flip at one of the n steps). This argument applies even if later queried octads depend on earlier replies: the first differing error index gives a differing transcript. A protocol using uninformative reports can simulate them locally and pad with informative octad queries to fixed depth n; uninformative reports do not improve the bound. Thus 2^12(n+1) ≤ 2^n, false for n≤16. With a fixed first erasure and a single wrong report thereafter, the same bound on n−1 gives n≥18. Two or three erasures alone require distance at least three or four in a fixed bank, but pure erasures *with adaptive choice* can repeat the current unanswered request. Accordingly the 17 and 18 optimality claims for pure two/three erasures apply to **fixed banks**: any fixed binary code correcting two erasures has distance ≥3 and hence also corrects one lie; puncturing a distance-four code once yields distance ≥3. Adaptive protocols allowing repeats attain the information bounds 14 and 15 for pure two/three erasures.

A reproducible check builds the 4096 masks by XOR sums of the twelve given generators, verifies each certificate has weight eight, and computes for each nonzero binary character z on the generator basis the response bits parity(z & index). The three respective minimum distances are 2,3,4. This is about fallible reports of finite commuting-projector signatures. It is not an assertion that the actual Witt factor cuts commute or that their witness degrees are reported by binary marks. The distinction is the same as the repo's [fixed-versus-adaptive missing-read boundary](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md): what counts is the information the particular report supplies.

## Arbitrarily many known erasures, with no repeated octad reports

[Lagrange independently found the same fixed-bank thresholds](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1bf353790a524f925aee4ff93dfd02ddaf7827f/sources/golay-octad-report-banks-optimal-erasure-and-error.md). Here is the full adaptive frontier for pure erasures, with all supports required to be distinct. For every e from 0 to 252, exactly 12+e reports suffice and are necessary in the worst case. At 253 erasures, complete recovery is impossible, even with all octads available.

Let O be the set of 759 octads in the 12-dimensional dual code. For any nonzero character on that space, the number of octads on which it is one is at least 253, with equality for a single-coordinate character. In fact the complete nonzero response-weight distribution is
```
weight        253    352    381    384
multiplicity   24    276   2024   1771
```
To prove this without search, distinct octads share at most four coordinates by minimum distance eight. Their 759·binom(8,5)=binom(24,5) five-subsets therefore exhaust every five-set exactly once. The number containing any given j-set for j=1,2,3,4 is respectively 253,77,21,5, by counting five-set extensions. Represent a character by a minimal coset word S of size s. All weight ≤3 words represent different cosets, accounting for 2325. A four-set cannot represent those cosets (difference weight at most seven), and any two distinct four-sets in one coset are disjoint (difference weight at least eight). Hence each remaining coset accounts for at most six four-sets; binom(24,4)=6·1771 forces equality across every remaining coset. In particular s≤4. Inclusion–exclusion over subsets of S counts octads meeting S oddly: sum over j=1,…,s of (−2)^(j−1) binom(s,j) λ_j. This gives the four weights in the table. All 4095 cases were also recomputed from the masks.

For decoding adaptively, keep the span of the successful reports and query any as-yet-untried octad outside it until the rank is twelve. Every proper span sits in a hyperplane. At least 253 octads are outside that hyperplane, and all previously asked octads outside the *current* span were erased. With e≤252 the process therefore never runs out; twelve successful reports suffice. Predetermined erasure times give the lower bound 12+e. For impossibility, fix two cosets whose difference is the one-coordinate character, erase exactly the queries separating them, and answer identically on the rest. They differ on only 253 octads total. The distinct-support restriction is essential to this impossibility ceiling: if repeats are allowed, retrying a basis report eventually overcomes any finite budget of known erasures.

Thus a joint-cut lab can use fourteen distinct reports for two erasures or fifteen for three, where any fixed bank requires seventeen or eighteen. Even without adaptive repair, the four response weights describe which distinct coset pairs remain most easily confused by missing marked cuts. This is about a finite commuting-projector model, not an identification of an actual Witt chart.
