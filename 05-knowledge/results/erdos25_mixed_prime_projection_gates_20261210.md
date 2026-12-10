# Erdős #25: joint projected gates for mixed affine rules

December 10, 2026. A partial answer to the mixed-modulus question in the [weighted affine-family note](https://github.com/eliottcassidy2000/math/commit/a748e3f318a328262d93a5f6f380e6abdc64872e). The [full-rectangle argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796902294959279) lets one replace a late witness by an early witness in the same marginal. The criterion below does not require those replacements to be allowed. It prices a cheap **joint projected congruence**, retaining the original activation threshold.

An actual singleton rule is a class \(r_m\bmod m\), tested at \(n\ge m\). For a finite prefix and its tail, suppose the tail admits a countable fractional cover by gates \((d_i,s_i,w_i)\), where \(w_i\ge0\): for each tail rule, the sum of \(w_i\) over gates satisfying \(d_i\mid m,\ r_m\equiv s_i\bmod d_i\) is at least one. If for every \(\epsilon>0\) some finite prefix has such a tail cover with \(\sum_i w_i/d_i<\epsilon\), then the activated union has logarithmic density equal to its undelayed profinite Haar mass. The same estimates hold for every common unit rotation (rotate all gates with the residues).

Indeed, an activated hit of a tail rule implies membership in its projected gates, and necessarily \(n\ge m\ge d_i\). The normalized logarithmic mass of any class \(s\bmod d\) checked only for \(n\ge d\) is at most \(1/d\), uniformly in the cutoff \(X\): with \(0\le s<d\), write \(n=jd+s\) with \(j\ge1\), so the harmonic sum is bounded by \(d^{-1}H_X\). Summing with the cover weights bounds the entire residual harmonic error by the cover cost. The same cost bounds its Haar mass without activation. Fixed finite prefixes have the periodic Haar limit, unchanged by their finite delays, so the tail bound proves convergence. The rule modulus \(m\) was never replaced in a lower bound.

In particular, suppose packets of rules have coprime gate coordinates \(d_{j,1},\dots,d_{j,s}\) on different affine rails and each packet is finite. A packet can contain an **arbitrary** subset of the allowed prime assignments, not necessarily a rectangle, and its gate costs at most \((d_{j,1}\cdots d_{j,s})^{-1}\), once their congruences are compatible. It suffices that these joint costs sum. There is no need for a summable budget obtained by projecting onto any one rail. More generally, a countably infinite packet can be used if it admits finite-prefix approximation in its own original activation, with arbitrarily small residual harmonic cost: truncate finitely many such packets, and cover the remaining packets jointly.

## Example: neither rail alone pays the gate budget

Choose two disjoint sequences of odd gate primes \(p_j,q_j\), with both reciprocal sums divergent and \(\sum_j1/(p_jq_j)<1/2\). For example partition a divergent prime reservoir by alternating successive primes, and start sufficiently far out; Cauchy–Schwarz bounds the paired product tail by the square-reciprocal tails. Leave another divergent prime reservoir available for new finite disjoint blocks \(B_j,C_j\), disjoint also from all gate primes. Choose the blocks with reciprocal sums so large that
\[
                  \left(\sum_{u\in B_j}1/u\right)
                  \left(\sum_{v\in C_j}1/v\right)>2p_jq_j.
\]
Also require each block still to have reciprocal sum at least one after deleting any single prime. Such finite blocks exist by divergence.

For each pair \((u,v)\in B_j\times C_j\) except one selected pair, use the singleton modulus \(m=p_jq_j uv\) and the CRT residue
\[
                 n\equiv0\bmod p_j u,\qquad n\equiv-1\bmod q_j v .
\]
All moduli are distinct, and each packet is genuinely nonrectangular. Its sum of reciprocal moduli is greater than one. Nevertheless each packet is covered by the single joint gate \(n\equiv0\bmod p_j,\ n\equiv-1\bmod q_j\), costing only \(1/(p_jq_j)\). This proves a deterministic density despite divergent reciprocal-modulus sum and divergent sums of the individual gate masses \(1/p_j\) and \(1/q_j\).

This example can also have dense vertical unit fibers with positive boundary in the original \(n\)-coordinates. For Haar-almost every valuation vector there are infinitely many packets with \(v_{p_j}(n)\ge1,\ v_{q_j}(n)=0\), some usable \(u\in B_j\) dividing \(n\), and some usable \(v\in C_j\) with \(v_v(n)=0\). To ensure the deleted pair does not matter, exclude its designated left and right prime at this step. These are independent events across packets and each has probability \(\gg1/p_j\), by the lower bounds for the block reciprocal sums and the independent geometric valuations. A finite unit neighborhood therefore has a fresh packet with a feasible \(q_j,v\) unit assignment and no conflict with its already specified coordinates. The fiber is dense; its average Haar measure is at most \(\sum1/(p_jq_j)<1/2\), so the vertical boundary has positive measure. The joint gate certifies density without closing that fiber.

This proves a mixed-factor **sufficient condition**, not a claim that arbitrary mixed-factor systems have such covers or that the unrestricted original problem is resolved.
