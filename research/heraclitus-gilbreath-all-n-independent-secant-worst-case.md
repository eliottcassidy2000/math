# All-N noisy secant budget by a three-path adversary

For N copies of the repeatable five-way register, with one unflagged wrong independent secant report in the whole product, the exact adaptive worst-case budget is **3N+2** for every N≥1. Queries are restricted to single-site secants, with no rereads. This closes the [3N+1 versus 3N+2 gap](https://github.com/eliottcassidy2000/math/blob/ea96b9e3a207614f0ccd0a07bec0e7d090379fd3/research/gauss-gilbreath-repeatable-five-way-honest-and-fault-budgets.md) and extends [Euler's exact N≤3 calculation](https://github.com/eliottcassidy2000/math/blob/2556eda5b6a603069f5f7c405f35510b0d6cdeee/research/euler-five-way-secant-product-exact-two-three-sites.md). The upper bound is the known consecutive local strategy. The proof below uses no search across sites.

## A binary triple inside the integer secants

Number the five words 0 through 4 in [Shannon's table](https://github.com/eliottcassidy2000/math/blob/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24/research/shannon-gilbreath-five-way-secants-exact-fault-frontier.md). Restrict each site to words {0,1,4}. Every permitted secant has at most two distinct values on this triple. For the unique four-valued chord this holds because 0 and 4 are its doubled pair; the other classes follow directly from the interval table. Give the learner the restricted triple, allow any binary partition of it, and even allow repeats. Proving a lower bound in this easier subproblem suffices. On three words, every nonconstant partition isolates a singleton. Call the answer rejecting that singleton “no,” independent of the numerical encoding of the answers.

## A truthful transcript with at least three reads at every site

Answer every constant query truthfully. For the first two nonconstant queries at each individual site, answer **no**.
- If the singleton is the same in both queries, the two other words still agree with both answers. Commit to either as the true word. They now need at least two distinguishing truthful reads to get distance two from its rival on this transcript, so this site must spend **at least four** reads total.
- Otherwise let C be the third word and commit to C. At this point C has no mismatches, and the rejected words A and B have exactly one mismatch each. Honest answers alone have not yet certified C; this site must spend **at least three** reads in total. If three reads suffice at this site, the last must isolate C, since one query isolating A or B cannot eliminate both already-mismatched rivals.

All later answers on the truthful transcript follow the committed word. Choices are made separately by site regardless of interleaving. A global leaf must distinguish a competitor differing only at the given site, so these are genuine lower bounds on the count at each site.

## The final read forces the extra two

Assume without loss that the strategy stops when the product word is determined. If the constructed truthful path already uses at least 3N+2 reads, we are done.

If it uses 3N+1 reads, flip its final answer to the answer of any viable rival just before that query. Such a rival exists before the last query and is ruled out by the real answer. It must have had one mismatch, otherwise it would still be feasible after the final truthful reply. On the changed transcript the true word and the rival are both feasible, giving at least one additional query.

If the truthful path uses exactly 3N reads, every site used exactly three. Its final query is therefore the first query isolating C in one site after rejecting the other two singletons there. Flip the final answer to “no.” At this site **all three words are now feasible with exactly one mismatch**: A spends it on the first query, B on the second, C on the third. All other sites can keep their actual words. Thus at least three feasible products remain, differing only at this site. Any permitted query has at most two outcomes on them, even given a promise of no further lies; two more queries are necessary in the worst case. Together this proves the lower bound.

The key is the two-answer ambiguity of the doubled chord pair inside a triple, not a restriction to sequential site processing. The lower bound even survives arbitrary binary reports *on that restricted triple*, but not arbitrary multi-site reports. The result concerns independent report faults, not permanent endpoint corruption, and is not a prime-adjacency result.
