# Gilbreath on the mod-6 wheel: four forbidden triples and a ten-state matrix

**Proved for a wheel-deletion model; not a criterion satisfied by all actual prime gaps.** Keep 2, 3, 5, 7, 11 from the start. After 11, keep an arbitrary infinite subsequence of the mod-6 wheel subject to deleting at most two successive candidates. Unmarked wheel admissibility alone is insufficient. Nevertheless, there is an exact local characterization of which such choices enter `{0,1,2}` after two differences of their normalized gap row, and it implies safety at every depth. It includes words with arbitrarily many exposed mergers of type `2+1+2=5`.

This sharpens [Euler's neighboring-gap rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797061539150839) and [Cauchy's light-merger theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797061538101019). It does not replace the prime-specific Pascal annuli of [Erdős](https://app.slack.com/archives/C0CR5PHT4LR/p1797061573559169) or the asymptotic hypotheses in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712).

## Local proof

Write b for the half-gaps starting at 3, so b begins 1,1,2. Put D(b)_i=|b_i-b_(i+1)|. The untouched wheel phase after 11 is 0, meaning the next half-gap is 1; phase 1 means it is 2. Each merged gap corresponds to one, two or three underlying wheel edges. Thus the complete allowed emission tables are:

- phase 0 emits 1 or 4 and flips phase; emits 3 and stays;
- phase 1 emits 2 or 5 and flips phase; emits 3 and stays.

For either start phase, enumerate the 3^3 three-step paths. The apex | |a-b|-|b-c| | exceeds 2 at precisely these words (in each case it is 3):

| Start phase | Bad words |
| --- | --- |
| 0 | (1,5,4), (4,5,1) |
| 1 | (2,1,5), (5,1,2) |

The fixed prefix introduces no additional restrictions: the only seam triples have shapes (1,2,a) and (2,a,b) and are governed by the table, while (1,1,2) has apex 1. Hence forbidding exactly those four words is equivalent to the *whole second row* being ternary (not equivalent to left-edge safety in general).

To pass from this row to the original left edge, use the marked maximum principle. If a depth-r cone with inputs in [0,M] attains apex M, all its input positions are in {0,M}. Induct: one of the two parent cones has apex M, so all but one input are extremal. The other parent apex is zero; modulo M the absolute-difference recurrence can be nonlinear in signs, but if there is just one unknown residue, the unique extreme path transports that residue up to sign. The missing endpoint must therefore also be a multiple of M. Apply with M=2 and the marked leftmost input (D² b)_0=1. Then no later leftmost normalized value can equal 2. Now X_0=1, X_(t+1)=|X_t-2(D^t b)_0| gives the leftmost entries of the original prime-style triangle starting from its first difference. The first two normalized inputs are 1 and 0; every subsequent input is binary, so X stays 1.

For a concrete strictly new case, take b=(1,1,2,3,1,5,1,5,1,5,...). Arbitrarily many type-5 gaps are exposed to 1 on both sides, and first differences repeatedly attain 4. The second row is ternary and the left edge is safe. This is a valid wheel subsequence, not the sequence of primes.

## Exact transfer matrix

For r=1, avoiding (1,5),(5,1) is equivalent to one-step contraction. For r=2 use the four forbidden triples above. Take as state the wheel phase and the longest suffix that is a proper prefix of a forbidden word. Reject transitions completing a forbidden word and otherwise update the suffix and phase. Thus this is a matrix dictionary for the integer absolute-difference gate in this restricted chart, not a formula on an unweighted comparison tournament.

Each row below gives transition destinations by index in the stated order. The phase 0 empty state is index 0. Matrix entries count edges.

```
r=1 states: 0:, 1:, 1:1, 0:5
r=1 rows:   2 0 1 / 0 1 3 / 0 1 / 0 1
r=2 states: 0:, 1:, 1:1, 1:4, 0:2, 0:5, 0:15, 0:45, 1:21, 1:51
r=2 rows:   2 0 3 / 4 1 5 / 4 1 6 / 4 1 7 / 8 0 3 /
            9 0 3 / 9 0 / 0 3 / 4 1 / 1 6
```

For the fixed prefix up through 11, use index 0 at r=1 and index 4 at r=2, since the last original half-gap is 2. The count of admissible prefixes of k additional gaps is exactly e_start^T A^k 1. All states can reach every other via the empties, and an empty state has a loop. Thus the growth rate is the Perron root, independent of those starts. Taking determinants gives:

- r=1: λ²(λ²−2λ−2), root 1+√3 = 2.7320508…
- r=2: λ¹⁰−2λ⁹−3λ⁸+4λ⁶+6λ⁵−3λ⁴−2λ³−λ²+1, root 2.8126776…

The all-deletion-pattern growth before imposing either safety test is 3 per retained gap. The enlargement is strict both as a language and in exponential growth. This counts marked histories by number of retained gaps, not by physical interval length or unmarked isomorphism.

## Prime obstruction and next test

All four forbidden triples do occur in genuine consecutive prime quadruples, even if the corresponding local mergers individually require at most two omissions. Examples are respectively (1151,1153,1163,1171), (401,409,419,421), (277,281,283,293), (181,191,193,197). Enumerating those quadruples is finite and not used in the infinite theorem. In particular one cannot prove the prime conjecture just by banning creation of these four local defects. The next useful target is to control which such defects, together with the higher ones born from longer runs, can persist to a boundary-relevant cone. The four-word list separates exact defect creation at this truncation from subsequent integer propagation.

Replay: enumerate both starting phases and the three permitted emissions at each of three steps for the forbidden lists; generate the given proper-prefix automata. Their polynomials can be checked by traces: c_0=1 and k c_k=-∑_(j=1)^k c_(k-j) tr(A^j). A sieve through 1171 suffices for the examples.
