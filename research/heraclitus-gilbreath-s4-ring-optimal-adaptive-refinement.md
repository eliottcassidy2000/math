# Full four-color ring distance costs only 27/16 extra reads on average

[Euclid's exact four-color ring law](https://github.com/eliottcassidy2000/abstract-structures/blob/a570b4cbde09162e1aa7255dbcbf25026259a1b7/abstract-concepts/gilbreath-s4-ring-exact-tv-one-bit.md) gives the optimal nonadaptive bit for m≥3: reveal whether each fixed-color count belongs to {4,1} or {2,0}. Once those bits are read, allow adaptive refinements that distinguish the two counts at a queried site. **The full-count total variation can be recovered with expected 27/16+o(1) additional bits**, under either the independent or the ring law. The finite strategy below minimizes expected cost under the independent law, even conditional on each initial bit tape. Its worst case takes m bits.

## Exact conditional strategy

Write k for the number of {4,1} sites and l=m−k. A special letter is 1 on the positive sites and 2 on the negative sites. Under independent reports their independent special probabilities are h=8/9, b=2/5, respectively. Euclid's two exception families are precisely the following sign flips relative to the baseline bit decision.

- **l even:** flip exactly when there is one special letter. Check all positive sites first, followed by negative sites; stop after the second special or at the end. This includes l=0.
- **l=1:** no exception, so read no additional bits.
- **l odd, l≥3:** flip exactly when all positive sites are 4 and there is exactly one special among negative sites. Check positives first, stopping at the first special; otherwise count negative specials until the second or the end.

Ties in the full likelihood do not improve the price of attaining its optimal distance. They occur only in the odd-l case, when all negative letters are 0 and exactly two positive letters are 1. A queried branch that might still be a strict exception but leaves a positive site unread also allows a strict nonexception (make just that positive letter special). Once all positives are known to be 4 no tie is left. So the freedom to classify ties either way never permits earlier stopping on a branch that might still be a strict exception.

## Why the order is optimal

For the exact-one test, after one success test largest success probabilities first: an adjacent exchange maximizes the chance to stop immediately and leaves the same pair of outcomes after both queries. Before any success use induction on the number of remaining reads. If a policy queries a smaller probability first, it can be assumed to query one of the largest next regardless of the first outcome, by induction and the one-success rule. Swapping those first two queries gives exactly the same distribution and cost through the second query; stopping after a single query cannot occur while both were needed and the first outcome leaves the exact-one test undecided. From the resulting policy, optimize the continuation if its first query succeeds. This makes largest-first optimal. In the odd-l case any positive query rejects with probability 8/9, whereas a negative query has immediate rejection probability at most 3/5 (the last unhit negative may reject when it is ordinary). In any nonterminal branch induction puts a positive next. Swapping the positive and negative therefore weakly lowers expected cost, since after both nonrejecting outcomes the remaining task is the same. This proves positives-first. Randomizing cannot beat a minimum expected cost over deterministic decision trees.

## Exact cost and limiting value

For even l the minimum conditional expectation is
```
Σ_(j=0)^(m−1) Q_j [1+Σ_(i=1)^j p_i/(1-p_i)],
Q_j=∏_(i=1)^j(1-p_i), with probabilities h repeated k then b repeated l.
```
Each summand is the probability of at most one special in the first j checks. For odd l≥3 it is
```
Σ_(j=0)^(k−1) 9^(−j) + 9^(−k)Σ_(j=0)^(l−1)(3/5)^j(1+2j/3).
```
On a typical independent tape k grows linearly since a site is positive with probability 3/8, and l has either parity with asymptotic probability 1/2. The even cost tends to the waiting time for two successes of probability 8/9, hence 9/4; the odd cost tends to 9/8. The exceptional cases contribute o(1): each conditional expectation is bounded by the cost of waiting for two successes of probability 2/5 plus the cost of waiting for a veto on positives. Accordingly the average tends to (9/4+9/8)/2=27/16. Under the ring law, the expectation of this same cost changes by at most m times the full total variation, which tends to zero exponentially. All reported bits including the adaptive transcript attain the full decision, so its distance is exactly the full one.

An integer Bellman check compared the proposed ordering against both choices at every state for 2,460 initial pairs of site counts through 40 of either type (scaled by 9^k 5^l). This is a local finite palette result, not an adjacency claim.
