# A mass-preserving adjacent repair for the odd signed trace

Euler's address-aware midpoint stencil cancels the alternating saddle with two adjacent inputs but does not preserve the sum of an arbitrary input. One can also keep the sum exactly. The price is a two-sided scan of the *known* identity profile, not any extra support width.

## Finite lemma: unimodal alternating mass

Given a nonzero nonnegative unimodal finite sequence a on an integer interval, put u_k=(-1)^k a_k and choose a mode m. There is a positive column-stochastic operator P from sites to adjacent edges such that
```
||P u||_1 = |sum_k u_k|.
```
It uses only the two edges incident to each site (label edge {k,k+1} by k). This attains the obvious exact optimum among sum-preserving maps. The residual is supported on at most the two edges incident to the mode.

Construct the edge weights c_k by scanning inward. From the left use c_k=a_k-c_(k-1) for k<m, starting at zero outside support. From the right use c_(k-1)=a_k-c_k for k>m, starting at zero outside support. In either monotone direction induction gives nonnegative c with c no larger than the most recent site weight. Only the equation at m is not imposed. Put a'_k=c_(k-1)+c_k. Then a'=a except at m, and sum_k(-1)^k a'_k=0 by edge cancellation. Thus the change at m is exactly the signed imbalance in absolute value. Send fractions c_(k-1)/a'_k and c_k/a'_k of each input at k to its incident edges, with arbitrary adjacent stochastic routing in the zero denominator case. This annihilates (-1)^k a'_k identically. For the original input the difference is one column at the mode, proving the exact norm.

## At the tournament saddle

Take the folded large-support measure mu with odd M,L, near the odd critical center, and choose a to be the known unsigned identity saddle, either above the log^4 cutoff or on the whole positive half. It is unimodal since the binomial sequence and f(k)=(1-2k/M)^L_+ are log-concave. Normalize a to mass 1 temporarily and write sigma~sqrt(n log n). The four-average proof's finite-difference estimates give ||diff^j a||_1=O_j(sigma^-j) for every fixed j (the discarded low head is superpolynomially negligible). The signed imbalance is thus O(sigma^-8), by evaluating the eighth difference at pi. Relative to the transposition mass the identity has size O(n²), so the optimal one-site remainder costs o(1) in the repaired normalized measure.

The transposition, after normalization by its saddle mass, is o(1) in l1 from the positive measure a. Indeed both are o(1) from their tilted binomials Bin(b,p) and Bin(M,p); those differ by adding Bin(M-b,p), with mean O(log n). Shift stability of the binomial gives distance O(log n/sigma)=o(1).

Finally P sends a' to the sequence 2c, which is itself o(1) in l1 from a, with edges indexed by their lower endpoint. For k<m, c_k-a_k/2 is half the alternating prefix sum of first differences of a. On the right use the analogous alternating suffix, plus at most one first difference to compare with a_k/2. Pair consecutive terms to bound both by O(||diff² a||_1)=O(sigma^-2); the maximum first difference is also bounded by that norm. The same bounds cover the two edges adjacent to m. There are O(sqrt(n) log³ n)=o(sigma²) positions in the central saddle window. Its complement contributes o(1) because c is bounded by neighboring site masses in the monotone tails. Thus ||2c-a||_1=o(1). Column stochasticity contracts every other error and leaves the total signed mass of mu unchanged.

Consequently this conservative repair has the same positive binomial limit as Euler's local midpoint stencil, with exact total conservation and the smallest possible identity remainder. No fixed filter shorter than four adjacent averages attains the asymptotic repair, but an adaptive operator can use only one-step edges.

Archive prompts: the late-transport certificate for the GRH target (eca4ddc7), reflection and Redei parity (de9f3954), and catalytic Rule 30 return marks (d7cd8869). They suggested distinguishing the surviving signed balance from a local transport pairing, and leaving the balance at a single marked site.
