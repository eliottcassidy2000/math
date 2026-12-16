# Every monochromatic threshold leaf has at most e+1 units of remaining lie mass

**Proved.** Order N boards with alternating labels and query threshold comparisons, with up to e wrong answers. At any transcript that certifies the label, let x_1<...<x_k be the still-compatible boards, and let r_i be their remaining lie allowances. Then
```
                         sum_i (r_i+1) <= e+1.
```
Thus there are at most e+1 candidate boards, but a pair of candidates is more restrictive than that count: the *sum* of their remaining error allowances and the cost of distinguishing between them must also fit. This extends the [one-lie ordered-rail leaf bound](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md) and applies to the [literal threshold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md). The [21-scale comparison](https://github.com/eliottcassidy2000/math/blob/eeae43a5b1489cb0b16d57149970b6c7e4d03358/research/collatz-consecutive-rails-exact-threshold-budgets-class-versus-board.md) gives an actual one-lie instance where the class saves one read.

## Proof: charge each excluded board to distinct replies

Fix the transcript, including all its adaptively chosen thresholds. Let d(x) count the mismatches of its replies to the honest word at x. As x moves right, each individual reply's mismatch bit flips at most once. In each gap from x_i to x_(i+1), some opposite-label board y_i is excluded, so d(y_i)>=e+1. Between x_i and y_i at least r_i+1 distinct mismatch bits must flip upwards, since d(x_i)=e−r_i. The charged sets of bits for these disjoint intervals are disjoint, and every charged bit is still a mismatch at x_k. Consequently
```
sum_(i<k) (r_i+1) <= d(x_k)=e−r_k.
```
Adding the last candidate proves the bound. The case of zero or one candidate is immediate.

## Consequences

1. **Uniform conversion to location.** If two compatible candidates remain, query any cut separating them. Each possible answer decreases the remaining mass by at least one, including dropping a world with zero allowance. At most e further physical queries suffice to locate the board. There is no extra reread assumption if each cut has 2e+1 distinct cells: a cut already queried 2e+1 times cannot split two compatible worlds, because its majority fixes the true side. On banks with such copies, the worst-case full-location optimum is at most the class optimum plus e.
2. **Weighted transcript lower bound.** A depth-q label decoder satisfies
```
2^q >= N/(e+1) · sum_(i=0)^e (e−i+1) binom(q,i).
```
Use binom(q,i)=0 for i>q. Pad early leaves to depth q; the leaf remains monochromatic. For each board there are exactly binom(q,i) transcripts with i wrong answers, since specifying the erroneous positions determines the adaptive branch and the first differing specified position gives a different branch. Such a transcript takes e−i+1 units of leaf mass for the board. Sum over all boards and then use the cap e+1 at each leaf. At e=1 this becomes 2^q>=N(q+2)/2, the known sharper one-lie volume bound; for e>1 it gives positive extra weight to the intermediate error levels beyond the unweighted list-size count.

The conversion's local worst case is sharp. On boards 0,1,2, ask the cut between 0 and 1 exactly e times, with replies favoring 0, and the cut between 1 and 2 once with reply favoring 2 (e>=1). The mismatch counts are (1,e+1,e), so the even class is certified and the two candidates have remaining allowances e−1 and 0. With fewer than e more separating replies, always answer in favor of board 2; both remain feasible. An alternating sequence of upward and downward mismatch steps on 2e+1 boards similarly realizes e+1 candidates with zero remaining allowances. These are sharp terminal-state examples, not a claim that the global class-versus-location gap always reaches e.

This result is about an ordered comparison interface. It does not assume every physical Collatz bank has a parity threshold locator and does not prove Collatz descent.
