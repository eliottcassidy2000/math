# The exact cost of systematic four-sparse distance-four readings

[Gauss's balanced doubling](slack_seminar_four_sparse_extended_hamming_all_degrees_20261210.md), with [Euler's one-light-slot refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796860922987959), attains the unrestricted binary distance-four length at every rank. The construction is not systematic. If the displayed basis bits must each be one of the readings, the length increases from \(k+O(\log k)\) to \(7k/4+O(1)\). Here is the exact optimum in that regime.

**Theorem.** A systematic binary linear encoder for \(k\ge1\) input bits, minimum distance at least four, and each output reading at most four inputs, needs exactly \(k+m\) outputs, where \(m\) is:
\[
\begin{array}{c|rrrrr|c}
k&1&2&3&4&5&k\ge6\\
\hline
m&3&4&4&4&5&\lceil3k/4\rceil.
\end{array}
\]

Proof. Write the generator as \([I_k\mid P]\). Each row of \(P\) has weight at least three (single-bit errors), and each of its columns has weight at most four. Hence \(m\ge \lceil3k/4\rceil\). Also two distinct rows of \(P\) have distance at least two, since their systematic parts sum to weight two. With \(m\le3\) there is at most one row. At \(m=4\) the four triples are pairwise allowed, but the unique weight-four row is at distance one from every triple. Thus there are at most four rows when \(m=4\). These are all the extra lower bounds in the table.

For the upper bound, use a simple 3-uniform hypergraph on the \(m\) check slots with \(k\) edges and maximum degree at most four. Each input's parity row is the incidence vector of its chosen triple. For a sum of one input row the check weight is three. For two, distinct triples have symmetric difference of size at least two. For three, the parity sum has odd weight and therefore at least one. Four or more input bits already contribute at least four in the systematic block. So this construction meets all distance and output-locality constraints at once.

Here is a general way to find the hypergraph. Whenever \(k\le\binom m3\), choose \(k\) distinct triples minimizing the sum of squared vertex degrees. If \(x\) has degree at least two more than \(y\), there are more edges containing \(x\) but not \(y\) than the reverse. Some edge with \(x\) and not \(y\) therefore has its \(y\)-replacement absent. Swapping to it strictly decreases the sum of squares, a contradiction. Consequently the maximum degree is at most \(\lceil3k/m\rceil\). This proves the desired bound for each entry of the table: check the first five directly, and for \(k\ge6\) use \(m\ge5\) and \(\binom m3\ge4m/3\). Starting from any \(k\) triples and performing the swaps is also a constructive method.

## Partial systematic form

If a binary distance-four encoder of length \(n\) and rank \(k\) has maximum reading arity four, the total count of incidences is at least \(4k\): the word made by turning on just one input has weight at least four. Every reading of arity one consumes three units of the total slack \(4(n-k)\). Thus at most \(\lfloor 4(n-k)/3\rfloor\) readings can report a single bit, including repetitions. In a length-optimal encoder only \(O(\log k)\) individual bits can be exposed this way. The balancing of old comparisons is mathematically necessary even when the user requests only a partially systematic chart.

The complete systematic construction changes the geometric question: instead of folding a two-layer simplex stencil without increasing locality, it distributes 3-element check labels almost regularly. Distance-four testing needs neither a random placement nor an enumeration of possible error triples: distinctness handles pairs, and parity handles triples.

## Any fixed distance and reading arity, for sufficiently large rank

The same systematic question has an exact eventual answer even when neither distance nor locality is four. Fix target distance \(D\ge2\) and locality \(L\ge1\). For all sufficiently large \(k\), the least redundancy is exactly
\[
m=\left\lceil (D-1)k/L\right\rceil .
\]
The counting lower bound is unchanged. To get equality, use a simple bipartite incidence graph with row degree \(h=D-1\), column degree at most \(L\), and no four-cycle. Begin with the columns assigned cyclically to the \(hk\) row incidences, using \(h\) consecutive distinct columns per row (once \(m\ge h\)). This gives the degree bounds. Among graphs with the same degrees, take one with the fewest four-cycles. If an edge \(a-x\) belongs to one, choose an edge \(b-y\) with both endpoints outside distance three of either \(a\) or \(x\). Such an edge exists once \(hk\) is larger than the maximum number of edges incident to these two radius-three balls, a constant depending only on \(D,L\). Swap \(a-x,b-y\) for \(a-y,b-x\). No new four-cycle can use just one new edge, since no old length-three path joins its ends. A four-cycle using both new edges would need both removed edges. So the switch strictly decreases the number of four-cycles, proving existence and supplying an algorithm.

Two parity rows of this graph intersect in at most one check. For \(\ell<D\) active data slots, write \(c_j\) for their counts at check \(j\). Since \(c_j\bmod2\ge c_j-2\binom{c_j}{2}\), the parity weight is at least
\[
h\ell-2\sum_j\binom{c_j}{2}\ \ge\ h\ell-\ell(\ell-1)=\ell(D-\ell)\ \ge\ D-\ell.
\]
Thus the systematic and check parts together have weight at least \(D\). In the four-by-four case the more economical regular 3-set construction above avoids the large-rank threshold entirely, because parity alone suffices for three active rows.
