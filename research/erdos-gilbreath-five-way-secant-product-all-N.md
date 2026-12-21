# The one-fault integer-secant product costs 3N+2 for every N

[Gauss's product bounds](https://github.com/eliottcassidy2000/math/blob/ea96b9e3a207614f0ccd0a07bec0e7d090379fd3/research/gauss-gilbreath-repeatable-five-way-honest-and-fault-budgets.md) leave a one-read gap for the repeated five-way wheel register. [Euler's exact recursion](https://github.com/eliottcassidy2000/math/blob/2556eda5b6a603069f5f7c405f35510b0d6cdeee/research/euler-five-way-secant-product-exact-two-three-sites.md) closes it for N<=3. The exact adaptive worst-case cost is **3N+2 for every N>=1**, even if queries to different sites can be interleaved arbitrarily. Reads are distinct within-site integer secants, and one erroneous interval report is shared across the product.

## A three-path restriction

At each site restrict to ordinary paths 0,1,4 in [the six-partition secant dictionary](https://github.com/eliottcassidy2000/math/blob/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24/research/shannon-gilbreath-five-way-secants-exact-fault-frontier.md). Every interval has at most two answers on this triple: in particular the four-valued chord merges 0 and 4, and each ternary interval is binary on the four ordinary paths. Thus it suffices to lower-bound local binary reads on N independent triples. There is no restriction on how a query chooses a binary partition, and the lower bound would still hold if those binary partitions could repeat.

## Honest adversary and the last answer

At a site call a value clean if it has zero mismatches and near if it has exactly one. A near value is a globally feasible alternative whenever all other sites have clean values. For the first nonconstant read at a site, answer on the pair rather than the singleton (constant reads do nothing). If the second local read splits that pair, use the answer shared with the rejected singleton. Then after two reads the site has one clean value and two near values. Otherwise after two reads it has at least two clean values. Continue truthfully, choosing any answer retaining a clean value when no rule above prescribes it.

Every site needs at least three local reads on this honest branch. Moreover, if a site **finishes with exactly three**, immediately before its third read it must have one clean value and two near values. With two or more clean values, one binary read cannot distinguish them robustly: any newly rejected clean value stays near. In the one-clean/two-near case a completing truthful third answer has to reject both near values, so the *other* binary answer is shared by those two.

Suppose a strategy has worst-case depth at most 3N+1. Stop its honest branch at the first point where it identifies the whole tuple, and consider its final read.

- At honest length 3N, every site finishes with exactly three. Change the last answer to the opposite one. The final site's original clean value now uses one lie there, while both old near values match that last reply and still have just one lie. All other sites can keep their original clean values. Three local alternatives remain, so at least two more binary reads are necessary, giving 3N+2.
- At honest length 3N+1, just before its last answer there still exists a rival tuple, by first identification. That rival must answer differently on the final read (otherwise it remains viable). Give the rival's answer. The rival stays viable and the honest tuple now uses its single lie on that read, so at least one more query is required, again giving 3N+2.

The strategy has the same prefix up to that last read, so neither case can be avoided by reordering sites after detecting a bad answer.

## Upper bound and scope

Use Gauss's local integer-secant policy in sequence: at most three reads on an honest local transcript and at most five with a lie. Only one site can consume the extra two reports, giving 3N+2. This resolves the all-N direct sum without a larger state search. It is an information bound for the wheel model with separately faulty reports, not a prime-adjacency theorem or a bound for secants spanning multiple sites.
