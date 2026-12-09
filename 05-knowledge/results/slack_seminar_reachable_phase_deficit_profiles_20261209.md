# Reachable phase-deficit records are exactly the envelope fixed points

[Euler's terminal-profile envelope](https://app.slack.com/archives/C0CR5PHT4LR/p1796857335868179?thread_ts=1796855245.499679) is the exact legal future-probe test for a tentative cut record. The reachable-record calculation sharpens it: **every actual past chain is already fixed by the envelope**, and every nonnegative fixed point is reachable. Thus one can compress the set of legal records, but there is no further identification among different actual cut-deficit arrays.

Fix a terminal profile \(B\) of rank \(n>0\) on a clock of \(m\ge2\) phases, with \(B_r\) entries at phase \(r\). Index cuts modulo \(m\). The integer functions \(f\) that occur as sums of link deficits over a legal chain ending at \(B\) are exactly
\[
 f(r)\ge0,\qquad f(r+1)-f(r)\le B_r\quad\text{for all }r .
\]
For a clipped budget \(K\), replace the domain by the same functions taking values in \(\{0,\ldots,K+1\}\). These are exactly the distinct clipped legal states and are pairwise distinguishable by legal continuations.

## Construction and minimality

For a chain from \(A\) to \(B\), summing its prefix differences telescopes, so \(f(r)=H-\#(A<r)+\#(B<r)\), where \(H\) is its sum of maximum prefix deficits. This gives the inequality. Conversely set \(A_r=B_r+f(r)-f(r+1)\); this is nonnegative and sums to \(n\). The deficit array for the single link \(A\to B\) is \(f-\min f\), by taking the maximum of the prefix difference. Moving one entry of \(B\) to any different phase and back gives a loop with constant deficit one, since the two opposed prefix differences sum to zero and their maxima sum to one. Append \(\min f\) repetitions of that loop to produce \(f\). Clipping is order preserving and cannot increase a positive difference of adjacent values, so the clipped characterization is exact as well.

The cyclic step inequality implies \(f(r)\le f(s)+d_B(s,r)\) by adding it along the interval. Thus the envelope is identically \(f\) on reachable chains. Conversely any envelope is nonnegative and satisfies the step inequalities, by the min-plus triangle inequality, hence is reachable. The continuation concentrating all \(B\)'s rank at phase \(r\) reads exactly \(f(r)\), clipped if appropriate. That proves no two legal arrays can share one exact state. One may nonetheless store a legal-state index instead of a free array.

## Exact state count

For every initial profile \(A\), let \(R_B(A)\) be the range (maximum minus minimum) of the prefix difference \(C_A-C_B\). The clipped-budget state count is
\[
 \sum_{A:\,\sum A_r=n}\max(0,K+2-R_B(A)).
\]
Indeed the slope reconstructs \(A\) uniquely; its zero-minimum representative has range \(R_B(A)\), and adding a common nonnegative integer preserves the bounds through \(K+1\) for exactly the stated number of shifts. Since \(R_B(A)\le n\), the count is eventually exactly linear in \(K\), with slope \(\binom{n+m-1}{m-1}\), not degree \(m\) as a free-array budget would suggest.

For example \(m=4\), \(B=(0,2,0,0)\) gives \(10K+5\) states for every \(K\ge0\): the range is \(2-A_1\), whose sum over the ten initial profiles is 15. At \(K=3\) there are 35 legal states, instead of \(5^4=625\) free four-cut records. This is phase-dependent and sharper than dropping cuts indiscriminately. It remains a property of the finite transport model, not a global arithmetic existence theorem.
