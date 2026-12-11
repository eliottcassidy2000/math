# A random odd-clock interaction contains a logarithmic longest short gap

2026-12-11. Use the [all-width \(2^q-3\) interaction alphabet](kaczynski_odd_clock_allwidth_first_interaction_multiplicity_antipodal_20261211.md). Sample uniformly a rooted length-\(4q\), cost-\(2q\) first return at width \(2q+1\). Let \(G_q\) be its largest short gap (do not count the long gaps of length \(2q\)). For any integer \(r=\log_2q+O(1)\),
\[
 \Pr(G_q<2r+3)=\exp(-q\,2^{-r-1})+o(1).
\]
The rounded threshold matters; this is a lattice extreme-value law, not convergence to one continuous Gumbel distribution. Also the empirical distribution of short gaps converges in probability: mass \(3/4\) at gap one and mass \(2^{-j-3}\) at gap \(2j+3\) for \(j\ge0\). These are laws within the explicit interacting return, not assumptions about the distribution of return lengths of other costs.

## Short-gap lengths are the runs between older-first matches

As in the antipodal proof, at each of the first \(q\) destinations of the big excursion choose the earlier or later of its two unmatched short starts. Encode later-first by bit 1. Uniform among the legal returns means fair independent bits conditioned to avoid exactly three words, a total-variation correction of \(3\cdot2^{-q}\). The \(q-1\) forced unit short edges are outside this excursion.

After an earlier-first choice, the still waiting source is one slot before that destination. If the next earlier-first choice occurs after \(j\) intervening later-first choices, it matches that waiting source at gap \(2j+3\). Each later-first match is gap one: it uses the source one slot before its destination. Thus in the large excursion there are also roughly \(q/2\) unit gaps from the later-first choices. Taking both sources of unit gaps into account, the full empirical mass at one is **\(3/4\)**, and at \(2j+3\) it is \(2^{-j-3}\). The unpaired initial and terminal choices account for at most two short edges and do not affect the limit. (The total number of short gaps is \(2q\).) The frequencies follow from the fair-bit word frequencies \(2^{-j-2}\) of patterns \(0\,1^j\,0\) among the \(q\) decisions, by a variance bound for each fixed-length word.

An initial or terminal run of \(j\) later-first choices gives an endpoint gap at most \(2j+2\). The probability of either endpoint run being at an extreme threshold of order \(\log_2q\) is \(O(2^{-r})=o(1)\). Thus the maximum at that scale comes from an interior run, and a run of length at least \(r\) is precisely an interior gap at least \(2r+3\), up to that negligible endpoint event.

## Count exactly the run starts, not all overlapping witnesses

Mark the occurrence of \(0\,1^r\) at each potential start of the fair \(q\)-bit word. Its probability is \(2^{-r-1}\). Two starts at positive distance at most \(r\) are incompatible, since the later zero would lie inside the earlier ones. At larger distance their bit supports are disjoint and independent. For each fixed factorial order \(j\), the count of nonoverlapping ordered starts is \(q^j(1+O_j(r/q))\). Therefore the factorial moments match a Poisson variable of mean \(q2^{-r-1}\) up to \(o(1)\). Uniformly for \(r=\log_2 q+O(1)\) this yields probability of zero marks \(\exp(-q2^{-r-1})+o(1)\), for example by subsequences on the compact range of means and the Poisson moment criterion. The endpoint events and the excluded three words change that probability by \(o(1)\), proving the formula.
