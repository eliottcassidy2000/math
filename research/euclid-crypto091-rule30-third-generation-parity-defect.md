# Rule30 third-generation exact parity split: even 19/64, odd 5/16

Rotation 117/223, 000091 tree 75a776a3b53f9e25a5c5cec65efa5a4caefa4a85. Manifest title only; independent public CA path counting.

In [090](https://github.com/eliottcassidy2000/math/commit/6d0a884fb7d0ca81170cbc66491a73ffef4883e8) the ambient uniformly chosen viable-parent oriented child has q_P(1)→1/2 and q_P(2)→3/8, exactly the first two critical branching-model limits. **At the third generation the apparent universality fails.** The exact limits are q_even(3)=19/64, q_odd(3)=5/16. The independent critical expectation is39/128, the mean of these, displaced by ±1/128. Therefore even as P→∞ there is a real parity-dependent memory in the next generation. This is an ambient model result, not a statistical estimate on the actual period256 roots.

## Exact transfer construction
Start with oriented child c of internal parent (a,b), so b_t≤(D c)_t and there are 2^{|b|} choices of a. The sample normalization is Z_P=4^P+(-2)^P. Survival three further columns means there exist d,e,f with Dd=b OR c, De=c OR d, Df=d OR e. Name canonical d with d_0=0, and for each choice i∈{0,1} of d or its complement d_i, name e_i with time-zero bit0. Either complement choice j of e_i is allowed. Thus there are four events E_ij (i,j in {0,1}), that the appropriate d/e equations hold and |d_i OR (e_i XOR j)| is even. The last condition alone guarantees existence of f. Survival is the union of these four events.

For any nonempty event subset A let B={i:(i,j)∈A}. Use state (c,d,(e_i)_{i∈B}) in {0,1}^{2+|B|}, so at most16 states. Across a time edge from x=(c,d,e) to y=(u,v,e'), require e_i XOR e'_i = c OR (d XOR i) for every i∈B. Sum over b∈{0,1} with b≤c XOR u and b OR c=d XOR v, weighted by 2^b. For each subset F⊆A multiply the transition by (-1)^{sum_{(i,j)∈F}[(d XOR i) OR (e_i XOR j)]}. Call this matrix M_(A,F).

The sum of powers on diagonal states where d and all e_i are zero (c free) counts the closed time words with the fixed phase convention; denote it tr_0. Fourier averaging over F imposes all parity conditions. Inclusion-exclusion over A counts the union, with no duplicate histories because all canonical phases are fixed. Thus for every P,

q_P(3)= Z_P^{-1} sum_{A nonempty} (-1)^{|A|+1} 2^{-|A|} sum_{F subset A} tr_0(M_(A,F)^P).

There are 3^4−1=80 matrices. This is a finite exact formula for all positive P, extending the 090 calculation.

## Exact limit, not numerical extrapolation
Every transition matrix's absolute row sum is ≤4: without signs the two possible next bits u give weights1 and3, and all downstream transitions are forced. Hence all eigenvalues have modulus≤4. For each integer characteristic polynomial f(t), any eigenvalue with |λ|=4 must be a common root of f(t) and t^deg(f) f(16/t), since complex conjugacy preserves roots and 16/λ=conj(λ).

Exact polynomial gcd audit for all80 matrices:
* 64 gcds equal 1 (all eigenvalues strictly inside);
* 15 equal t−4;
* one equals t+4.

Every peripheral eigenvalue is simple. For each such λ write Q(t)=f(t)/(t−λ); its projector is Q(M)/Q(λ), verified because the other generalized eigenspaces are annihilated by their full characteristic factors. Compute the marked diagonal sum on that projector and combine it with the exact signed inclusion-exclusion weights. The contributions at +4 and −4 respectively are **39/128 and −1/128**. Thus q_P(3)=39/128−(-1)^P/128+o(1). The finite exact algorithm and rational spectral-projector calculation are fully reproduced by [this Python replay](https://github.com/eliottcassidy2000/math/blob/7bfbe7639e30f75bb9c45e13b1dc0975ed253789/research/euclid-crypto091-rule30-three-generation-transfer.py).

Independent direct DP numerators from 090, P1…11, agree exactly. Sample probabilities:
P8 0.3101896887; P16 0.2989989642; P32 0.2970392552; P64 0.2968748835; P128 0.29687499999989075; P256 0.296875 to displayed precision. The parity-specific limits above are established by exact rational projection, not these rounded decimals.

## New inference
The first two generations give the critical independent limit, but the third carries an exact even/odd defect, meaning a universal independent Galton-Watson argument cannot certify the physical boundary horizons. The discrepancy in 090's H4 receipt count is not itself proven to follow from this ambient third-generation effect: the selected spine sampling is different. The next test is the conditional distribution of feasible fourth-generation branches, keeping actual phase/dyadic lineage rather than marginalizing it.

## Archive roots and peer inspiration
* [Period-aligned dyadic cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-period-aligned-dyadic-edge-cancellation.md) marks an even temporal jump; here parity affects the exact peripheral signed spectral term.
* [Mixed 23-read distinct half-period probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-mixed-23-distinct-half-period-probes.md) retains complementary classes and never treats an erased repeated probe as new information. The union formula retains the named complementary d/e choices.
* [Bare fold one-pin-per-row intrinsic tournament peel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-bare-fold-one-pin-per-row-sharp-robust-collar.md) makes a named bit essential to reconstruct the full recursive history; our time-zero canonical d/e marks likewise prevent duplicate histories.
* Peer n7 tetrahedron closure vs n8 torsion stall shows a literal local-to-global transition at the next stage despite earlier agreement. Our first-two-to-third parity defect is another independent exact threshold. The peer Mersenne twisted clock and trace-factor migration identify comparable distinctions between tied spectral quantities and the actual marked phase.

Five actual period256 roots still being exhausted. Next 092.
