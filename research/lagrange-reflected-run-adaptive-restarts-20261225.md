# Adaptive restarts remove the logarithmic loss in reflected agreement runs

For fair input parity bits, let L_n be the maximum agreeing run in the first n columns of the two paths initially on Y=C+MX, M≡5 or 7 mod 8, C∈Z₂. Uniformly in the initial line and r≥2,
```
Pr(L_n ≥ r) ≤ min(1,4n·2^(-r)),
Pr(L_n < r) ≤ exp(−floor(n/16)·2^(-r−1)) + exp(−n/8).
```
In particular L_n−log₂n is tight, uniformly in the initial line; the lower tail at distance k below the center decays at least doubly exponentially in k, up to the exp(−n/8) term and absolute constants. This strengthens [Heraclitus's disjoint-block lower estimate](https://github.com/eliottcassidy2000/each-problem/commit/f682f072d224422e51b94866671a682e102de545), which pays a factor r+3. It does not assert convergence to a limiting extremal law.

## Proof

Use two established inputs from that note: after any input-prefix stopping time the reflected line stays in this slope class; a compatible line is reached within three columns with probability at least 1/2. Given a compatible line, the next j columns all agree with probability 2^(−max(j−v,0)), v=v₂(M−1)∈{1,2}, and the unconditional bound at any initial line is 4·2^(−j). The latter yields the union bound.

At the start of each trial, look for a compatible line but stop looking after three columns. If none is found, restart there. Otherwise follow the run only until its first disagreement (failure), or after r agreements (success), and restart immediately. Each trial has conditional success probability at least 2^(−r−1). Its duration D, conditional on the whole past, is stochastically dominated by 6+G where Pr(G≥j)=2^(−j) for j≥0: access uses at most three steps, the agreement length is dominated by 2+G, and the failure bit uses at most one more. Each trial takes at least one step. All trials may be defined on the infinite tape, whether or not a success has already occurred.

Let K=floor(n/16), a=4/3. Iterated conditional expectation gives E[a^(D₁+···+D_K)]≤[a⁶·3/2]^K. Thus the chance that these K trials cost more than n steps is at most a^(−n)[a⁶·3/2]^K≤exp(−n/8); the logarithmic decay constant is (10 log(4/3)−log(3/2))/16>1/8. The probability none succeeds is at most (1−2^(−r−1))^K. No independence of trials or of their lengths is assumed. This proves the lower-tail estimate. At the relevant scale r=floor(log₂n)−k, K·2^(−r−1) is bounded below by an absolute constant times 2^k for n≥32; the upper bound at r=ceil(log₂n)+k is at most 4·2^(−k).

## What entrance conditioning preserves

A fixed input parity prefix of length h fixes one residue of X modulo 2^h. After that prefix, unused fair input bits remain fair, so the bound applies to the n columns *after* entrance, including mixtures of entrance prefixes at an input-prefix stopping time. For a physical finite sample uniform among N consecutive representatives of one entrance residue, the unread n bits have total variation distance at most min(1,2^n/N) from Haar: the time-h position on the fixed branch is an odd-affine function of the progression index, hence permutes residues modulo 2^n. The same estimate applies to the run event by data processing. This statement needs an entrance that only reads the used prefix (and for the integer estimate a consecutive progression sample). It does not justify arbitrary survivor or future-conditioned entrance banks. As usual, interpreting both as positive orbits requires positive starting values on the selected sample.

The source context is Plasma's [reflected words chapter, lines 491–565](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/reflected_words.tex#L491-L565): the fixed-block law and the named 001/100 construction concern different observables than the extreme-run tail.
