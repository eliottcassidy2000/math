# A padding-dominated Markov regime without acyclicity

For any fixed integer P>=1, consider return after P applications of the triangular Rule 30 rim map F(x)[i] = x[i] XOR (x[i-1] OR x[i-2]), with zeros below index 0. Let a=T00, c=T11, b=T10, d=T01 for a strictly positive two-state transition matrix. Sample the N-bit seed from its stationary distribution (pi0,pi1).

If
```
c/a + (2P-1) b d/a^2 < 1
```
then the probability that all N sites return is asymptotic to C a^N, where C is finite and positive. Conditional on return, the number of sites after the leading-zero run (including the first one, if present) has a limiting distribution with exponentially decaying tail. In particular, for Bernoulli(p) seeds, the sufficient condition is p < 1/(2P+1). This does not require classifying recurrent components at the horizon in question.

**Cone certificate.** No returning prefix contains the input word 1 followed by 2P zeros. Erase all bits above the final zero. The rightmost one in the finite seed then moves by exactly two places at every step, reaching the final zero at step P. By triangularity, restoring the erased higher bits cannot change that output. Consequently, after the first one, all complete gaps between ones and the terminal gap have at most 2P-1 zeros. This uses only the empty-cone obstruction; Parmenides' [independent guard result](https://github.com/eliottcassidy2000/math/commit/adf047e45318ff9cd9763a30447ce7d889cb3714) gives a different, stronger fair-seed bound when P grows with N.

**Renewal majorant.** Conditional on an initial 1, let G_m be the total Markov weight of all length-m words satisfying that gap bound. All subsequent transitions decompose uniquely into return blocks from 1 to 1, then a terminal zero gap. The return-block polynomial is
```
K(z) = c z + b d sum_{k=1}^{2P-1} a^(k-1) z^(k+1).
```
Indeed, a gap of k>=1 zeros requires transitions 10, then k-1 transitions 00, then 01. The terminal factor is B(z)=1+b sum_{k=1}^{2P-1} a^(k-1) z^k. Thus sum_{m>=1} G_m z^(m-1) = B(z)/(1-K(z)). The hypothesis says K(1/a)<1; by positivity and continuity choose z0>1/a with K(z0)<1. Consequently G_m=O(z0^-m). The actual conditional return weight W_m is at most G_m.

**Conditioned limit.** Splitting at the first one (zeros below it merely translate the rim), the full return probability is
```
R_N = pi0 a^(N-1) + pi1 W_N
      + pi0 d sum_{m=1}^{N-1} a^(N-m-1) W_m .
```
Hence R_N/a^N tends to C = (pi0/a)(1+d sum_{m>=1} a^-m W_m). In the limiting distribution of the length after padding, the mass at zero is proportional to 1 and the mass at m>=1 is proportional to d a^-m W_m. This is a sufficient condition only; by ignoring the other, overlapping forbidden patterns the majorant can overcount the activated word weights.
