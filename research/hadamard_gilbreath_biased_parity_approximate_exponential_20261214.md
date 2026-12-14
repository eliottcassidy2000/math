# A biased parity tail blocks uniform approximate memory after the gate closes

In the cap-two iid fold, let p=P(X odd) be biased, 0<p<1 and p!=1/2. At a dyadic cut N consider all attainable histories of length N. Suppose each history can choose an arbitrary mixture of D shared forecast laws, and each forecast is at most epsilon away in TV, uniformly over histories. Then

    log_2 D >= N[C(p)-O(epsilon+2^-N)]-O(h_2(epsilon+2^-N)),
    C(p)=1+h_2(p)-2h_2((1-sqrt(|1-2p|))/2)>0.

For every sufficiently small fixed epsilon no fixed number of states works, even when the state selection is randomized and only the next N outputs are required. This is a uniform conditional approximation statement, not an approximation estimate for the unconditional law of the entire process.

The [all-width cut factorization](https://github.com/eliottcassidy2000/abstract-structures/commit/01da9569bc2ddcec76eaeaeac928ad1c2f797cf8) supplies the binary transport; at dyadic N it follows directly from Lucas. For each nonzero old parity word x, choose one corresponding attainable output history. The first 1 has occurred, so every future output is binary. Inverse Pascal on the next N parities produces Y=x XOR B with iid Bernoulli(p) noise B; there is no rare future event to condition on. Use uniform x among nonzero words as a test ensemble. Including the missing x=0 for comparison changes the ideal joint law by only 2^-N. For the approximate laws, decode all future symbols by their parity even if a simulated symbol is 2; this cannot increase TV.

The joint law of the test word and decoded approximate future is now within delta=epsilon+2^-N of the product of N symmetric binary pairs. The selected hidden state makes the two blocks independent. The [common-state entropy estimate](https://github.com/eliottcassidy2000/math/commit/e91d99070fed90dd0275ab9d8ba3d6fc50483e51) with this delta, but without any early-gate debiting, gives
     
    log_2 D >= N[1+h_2(p)-2delta-2h_2((1-sqrt(max(0,|1-2p|-2delta)))/2)]-h_2(delta).

For fixed p strictly inside the biased range, the coefficient differs from C(p) by O_p(delta). The key contrast is that for fair parity the old tape goes silent at the first 1, while biased parity keeps a live noisy channel after that point. No conclusion about prime gaps is asserted.
