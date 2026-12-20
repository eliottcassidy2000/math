# Exact adaptive pooled-XOR budget for the four-toggle plateau

This extends [Heraclitus's fixed pooled bank](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md). Queries are arbitrary linear parities in the 12 raw input bits, with rereads permitted. Subtract the known parity of the reference tape from every report. The target is now zero on the four named toggle coordinates; every bad tape has a nonzero difference there, and all 15 nonzero differences occur on the deletion witnesses.

Write g(d)=d+ceil(d/2)+ceil(d/4)+ceil(d/8). The exact worst-case number with feedback, t silently wrong bits and e announced erasures is **g(t+1)+t+e**. The fixed cost is g(2t+e+1). At e=0 the adaptive budgets for t=0,1,2,3,4,5,6,7 are 4,6,9,11,15,17,20,22. The feedback proof works for every t and e, including when both kinds of fault are present.

## Lower bound: the all-zero prefix

Suppose the maximum is n. A policy can be padded with dummy reads after deciding. On the all-zero unerased transcript, take the first n-t-e probes. Their restriction to the four deletion coordinates must have minimum nonzero weight at least t+1. Otherwise a nonzero deletion witness mimics that prefix with at most t lies. In the remaining at most t+e attempts, erase the first e reports and give truthful reports for the witness thereafter. Zero sees the same path with at most e erasures and t lies. This is impossible. If n<t+e the same suffix argument works with an empty prefix. Apply the binary linear Griesmer bound to the prefix. The argument is valid even when probes use the other eight coordinates: on the deletion witnesses those coordinates do not change.

## Upper bound: retire a probe at its second zero

Run a fixed minimum distance-(t+1) bank on the named four coordinates, attaining length g(t+1) by Heraclitus's construction. Retry erasures, here and below, until the report is not erased. Let r be the number of 1 reports. For r=0 accept, and for r>t reject. Otherwise keep the r probe instances that reported 1, including their multiplicities.

For any still viable bad tape, let u of those r probes have true bit 0. If its codeword has weight w>=t+1, the first phase already disagreed in w-r+2u places. Thus the bad tape has at most r-1-2u lies left.

In the second phase, read those probes again in any order, retiring each instance as soon as it has produced two unerased zeros in this phase. Count all reports from this phase. There can be at most 2u zero reports on genuinely zero instances and at most r-1-2u false zero reports on genuinely one instances. So a viable bad tape can never give r zeros. The actual zero tape has at most t-r lies left and can never give t-r+1 ones. Race those two thresholds: by t unerased reads one is reached. If all instances are retired sooner, the zero threshold has already been reached. Add at most e retries globally.

This is an abstract verification wrapper: any binary fixed bank separating a reference from its bad set at distance t+1 can be made adaptive against t lies with at most t further unerased reads, plus e attempts for erasures. Matching the lower bound here needs the full deletion subspace. The result concerns exactly this finite parity plateau, not unrestricted raw magnitudes, distinct-only queries, or prime adjacency.
