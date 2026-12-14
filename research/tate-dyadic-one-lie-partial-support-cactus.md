# Adaptive one-lie dyadic repair with partial support

The [rank-one edge reduction](https://github.com/eliottcassidy2000/math/blob/175d2e8bc737320ad5eb9795fd0f14439fd1fee6/research/tate-rank-one-dyadic-noisy-edge-bank.md) gives a cut on the support of size \(h\), plus \(t=g-h\) independent outside bits. Physical queries are any edge of that support (a parity of two vertex labels) or a read of one outside bit. There is one adversarial lie overall. The baseline clean information is \(g-1=h-1+t\).

**Exact partial-support regime.** For \(3\le h\le 2^{t+1}\), the optimal adaptive worst-case cost is
\[
h+2t+1.
\]
If \(h=1\) or \(2\), there are just \(g-1\) independent bits and the optimum is \(2(g-1)+1\) for \(g\ge2\) (zero when \(g=1\)). In the remaining mixed regime the cactus strategy below gives an explicit upper bound; we do not claim it always optimal. In contrast with the full-support sphere bound, the partial-support lower bound here relies on the physical isolation of outside bits.

## Lower bound on a truthful path, and the last response

On any truthful transcript, each outside bit has to be read at least twice: changing that bit on the input would otherwise produce exactly the same answers after at most one lie. The graph of queried edges within the support must have every nontrivial cut crossed at least twice, by the same indistinguishability argument (flip the vertex labels on that shore). For \(h\ge3\) this costs at least \(h\) edge queries. Thus if a strategy were to stop in at most \(h+2t\) queries, every truthful path would use exactly \(h+2t\), and its support queries would form a connected degree-two spanning multigraph, necessarily a cycle.

Follow any truthful path up to the final query and then give the wrong answer. If the final query reads an outside bit, that bit has one earlier read. The observed disagreement can be explained by either value of the bit, with one lie in different places. If the final query is a support edge, the replies on the cycle have odd parity, so changing any one cycle bit produces an even-parity cycle pattern. Every such correction corresponds to a genuine cut on the cycle, and different corrections give different inputs compatible with one lie. No additional queries are allowed on either branch. This contradicts correctness, proving \(h+2t+1\). For independent bits, the corresponding truthful bound is two reads per bit, with an indistinguishable pair if the final response is flipped. Two reads per bit and a third if there is a mismatch attain the bound; once a mismatch occurs, read all remaining bits just once.

## Cactus protocol and the exact regime

Build disjoint cycle blocks on the supported vertices except that each block shares one already attached root vertex. A cycle of length \(b+1\) attaches \(b\ge1\) new vertices; a length-two cycle means a repeated edge. Each outside bit is also a length-two check, carried out after the supported cycles. Process the blocks in order, reading each once around. If its parity is even, it is clean. If odd, the unique lie has been spent in this very block; localize it with at most \(\lceil\log_2(b+1)\rceil\) truthful chord queries as in the [cycle syndrome strategy](https://github.com/eliottcassidy2000/math/blob/175d2e8bc737320ad5eb9795fd0f14439fd1fee6/research/tate-rank-one-dyadic-noisy-edge-bank.md). After resolution, read all untouched blocks as trees (an outside bit just once). This is valid because the blocks share only an already read vertex and the global lies have been exhausted.

A failure on block \(i\) costs the baseline \(g-1\), plus \(i\) checks already bought, plus at most \(\lceil\log_2(b_i+1)\rceil\). Thus budget \(g-1+R\) works if the attached support block capacities satisfy \(b_i\le 2^{R-i}-1\), leaving room for the \(t\) length-two outside checks at the end. For \(h\ge2\), take any \(R\ge t+2\) with
\[
h-1\ \le\ \sum_{i=1}^{R-t-1}(2^{R-i}-1)
        \ =\ 2^R-2^{t+1}-R+t+1.
\]
Fill the capacities from the start, truncating the last occupied block, and then process the outside checks. If all replies are truthful the spent checks are simply the number of occupied blocks, at most \(R-1\). When \(h\le 2^{t+1}\), choose \(R=t+2\): the support fits in one cycle and the cost is \(h+2t+1\), proving equality. For example \(h=8,t=2\) needs exactly 13 queries: compare 15 fixed with one lie, and 9 clean.

At full support (\(t=0\)) this construction attains the sphere bound \(h+R\le2^R\) with worst-case \(h-1+R\). It is the block-cycle version of the [parallel prefix-check solution](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4). Here the distinct conclusion is the partially supported case, where each outside coordinate constrains the clean path itself. Method draws: the [independent verified-prefix lie budget](tate-paley-shared-lie-budget-all-digits.md) for spending no further safety overhead once the sole lie is found; [Gilbreath bounded interval lists](gilbreath-noisy-interval-long-lists-terminal-silent-three-contact-recovery.md) for isolating the damaged block before spending recovery queries; and [tournament saturated-history mergers](../05-knowledge/results/tangent-topology-lifts-quartet-congruence-and-first-collision.md) for distinguishing local pieces from the total ordering cost.
