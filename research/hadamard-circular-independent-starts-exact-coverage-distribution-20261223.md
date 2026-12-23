# Exact coverage time for independent starts on a rotating directory circle

Circular pass 61, directory 000000 (README, read; no mathematical source theorem). Standalone circle combinatorics motivated by the user's requested randomized circular traversal and Gauss's mechanical balanced-reader comparison.

Let N sites on a circle, A named readers independently choose uniform start positions with replacement, and each visits one next site per round in a common cyclic direction. After t rounds every site is covered iff the maximum gap between distinct starting positions is <=t. Repeated starts do not help.

Let S(A,k) be Stirling numbers of the second kind and
```
C(N,k,t)=[z^N](z+z²+...+z^t)^k
        =sum_{j=0}^k (-1)^j binom(k,j) binom(N-jt-1,k-1),
```
with out-of-range binomial zero. Then the EXACT distribution is
```
Pr(T<=t)=N/N^A * sum_{k=1}^{min(A,N)} (k-1)! S(A,k) C(N,k,t).
```
Proof: with k distinct start sites, select a marked first site (N choices) and positive circular gaps, each <=t, summing to N. Each set has k possible marks, so the number of eligible k-site sets is N C/k. Assign the A named readers surjectively to those sites in k! S(A,k) ways. Divide by N^A. The coefficient identity is ordinary bounded-composition inclusion-exclusion. T≤N, so E T=sum_(t=0)^(N-1)(1−Pr(T<=t)). This is exact, no independence approximation for the gaps.

At N=223,A=17, exact integer evaluation followed by decimal conversion gives:
```
E T = 45.12219912348
median 43; 90th percentile 61; 95th percentile 68; 99th percentile 83
Pr(T<=14) = 1.6812957988250e-16
Pr(T<=35) = 0.2137041529
Pr(T<=50) = 0.7292852612
Pr(T<=70) = 0.9611039705
```
Compare the deterministic balanced start layout, which finishes in ceil(223/17)=14 rounds by maximum gap. Individual random offsets remain independently valid one-reader laps; this collective coverage calculation neither resets any reader's start nor substitutes collective coverage for the requirement that each reader completes all N positions. The large gap is a mathematical warning against assuming distinct random starts are coordinated.

The same formula with k=A and no occupancy sum gives distinct uniform starts: Pr(T<=t)=N C(N,A,t)/(A binom(N,A)). If the starts are conditioned on k distinct sites, only this k remains, uniform because assignments are symmetric.

Archive: curried reversible hole clocks (finite cyclic return), sparse Fibonacci ballot count (two endpoint and middle count constraint), CRT phase marginal cycle distance (named component ownership). Gauss's mechanical start word gives the deterministic optimum at every round; independent random starts instead obey the exact circular-composition law above. This is neither a scheduling change nor a report of actual other agents' start choices.
