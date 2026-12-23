# Sharp minimax marginal-code entropy for finite carriers and grouped conjunctions

Crypto-notes ordered cycle 000143 (184/223). Source: [pinned 000143](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000143-beyond-five-n-gates). Read README and the mathematical sections of tex/gates.tex and tex/full.tex on conditional lengths and forest weights. The following is a standalone finite entropy theorem, not a claim about circuit lower bounds or their proof.

## Exact finite dual
Let S be a nonempty finite set of feasible tuples. For probability vectors p_i on the coordinate alphabets, price a tuple s by L(s)=-sum_i log_2 p_i(s_i), using ideal real Kraft lengths. Then
`min_p max_(s in S) L(s) = max_(mu in Delta(S)) sum_i H(mu_i).`
For every mu the average length is at least the sum of marginal entropies by relative entropy. Conversely maximize that sum over mu. Every symbol occurring in S has positive marginal at a maximum: mixing in a tuple containing a missing symbol gains a term of order -epsilon log epsilon, while existing positive symbols have bounded derivatives. At the maximum mu*, the directional derivative towards point mass at s is precisely L(s)-sum_i H(mu*_i), with p_i=mu*_i. It is nonpositive for every s, giving the matching upper bound. This works for arbitrary feasible carriers, not merely graphs of functions.

For a deterministic map from M inputs to outputs with positive fiber sizes n_z, price the entire input as one block and output independently. The optimum is exactly 2 log_2(sum_z sqrt(n_z)). Set A=sum sqrt(n_z), q_z=sqrt(n_z)/A and p_x=1/(A sqrt(n_f(x))). All feasible tuples then have product probability A^-2. Conversely if every product is at least c, 1≥c sum_z n_z/q_z≥c A² by Cauchy-Schwarz. For two-input AND the value is 2 log_2(1+sqrt(3))=2.89996862695 bits, saving 0.10003137305 relative to three independent fair bits. This sharpens the tenth-bit motif without depending on a larger circuit. For a k-input conjunction with all inputs one block, the saving tends to one bit.

## Exact arbitrary grouping
Split a conjunction into r nonempty blocks, each with M_i=2^{b_i} symbols and one distinguished all-one symbol. Price each block independently plus the output. Put h for binary entropy and c for the probability of output 1. Let t_i be the success probability of block i, necessarily t_i≥c. By conditioning on success, its entropy is at most h(t_i)+(1-t_i)log_2(M_i-1), optimized at t_i=max(c,1/M_i). Thus the dual objective is bounded by
```
F(c)=h(c)+sum_{i:cle1/M_i}log_2 M_i+
sum_{i:c>1/M_i}[h(c)+(1-c)log_2(M_i-1)].
```
Above 1/2 all terms decrease, below min_i 1/M_i the function strictly increases. In the remaining interval each upper bound is simultaneously attained: choose nested success events [0,t_i] in a common uniform [0,1] space, whose intersection has probability c because min t_i=c, and choose the other symbols uniformly on failure. Hence the exact minimax price is max F, not just a bound.

F is strictly concave; its derivative is continuous across activation thresholds. At a fixed active set I the critical point is
c=1/(1+ (prod_{i in I}(M_i-1))^{1/(|I|+1)}).
Choose the one lying in the corresponding activation interval, allowing equality. For all singleton blocks the optimum remains r+1, so no saving is possible in this worst-case model. With one larger block and otherwise singleton blocks the larger block contributes its full two-coordinate saving, but the singleton blocks contribute none. If all blocks have equal alphabet size M, the closed price is
(r+1) log_2(1+(M-1)^{r/(r+1)}).
The saving from r log_2 M+1 converges to 1-h(1/M), by differentiating log_2(1+(M-1)^x) at x=1. Pairs give a limiting saving 0.18872187554 bits, even as the number of pairs increases indefinitely. This is the precise difference between one aggregate output constraint and many independent saved constraints.

## Three overlapping pair observers: a different golden ratio
For AND with coordinates X,Y,Z, maximizing H(X,Y)+H(X,Z)+H(Y,Z) is different from the grouped budget above. Symmetry X↔Y and concavity allow p00=a, p01=p10=b, p11=c. In natural log units the objective is -a log a-4b log b-3c log c-2(a+b)log(a+b). All four masses are positive at optimum (the XY term alone forces this). Under a+2b+c=1 stationarity gives a(a+b)^2=b²(a+b)=c³. Therefore b/a=phi, c/a=phi^{4/3}, where phi²=phi+1. Normalize a=1/(1+2phi+phi^{4/3}). The exact maximal pair entropy is -3 log_2 c. This is a separate constrained marginal polytope, not the earlier AND price.

## Archive crosswalk
* [All-base adjacent-digit entropy](https://github.com/eliottcassidy2000/math/commit/f53c8930a2ea82322c5b2ba544d360cd2edea54b) obtains log(phi) from carry language restrictions. Here phi comes from overlapping pair marginal stationarity; unlike a digit language it is a finite probability law.
* [AMM 12592 Bernstein capacity threshold](https://github.com/eliottcassidy2000/math/commit/8594b303a77d5370422db7252e380b1b5d267f36) obtains its golden root from tangency, not from Fibonacci words. The present pair observer gives exactly the same quadratic by eliminating the shared multiplier, but not the same capacity value.
* [Weighted face entropy rigidity](https://github.com/eliottcassidy2000/abstract-structures/commit/1960434d5dd4090b7219d7828834459e431dc693) uses projection entropy and product rigidity. Here the maximizer instead is generally not product on the feasible carrier; the real Kraft dual uses marginal products only as the observer's price.
* [Peer spectral-cut hidden entropy](https://github.com/eliottcassidy2000/math/commit/1ff0c3e2f62a9104b34b0bedb9d1af705394264c) retains the full marked bank but varies entropy at singular cuts. Analogously, knowing just separate alphabet cardinalities cannot determine joint feasibility or its entropy tariff. The dual provides the finite carrier analogue: the actual set S must enter, not merely the alphabets.

Application direction: tournament tilings with shared seam marks are finite carriers. The formula separates local tile-description lengths from the entropy maximization on jointly realizable completions. It does not by itself establish a Chan–Pak inequality or an open conjecture.
