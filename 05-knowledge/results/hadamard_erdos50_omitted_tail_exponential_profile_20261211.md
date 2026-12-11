# The discarded totient tail has an endpoint exponential profile

Independent complement to [Hardy's sharp unconditional tail rate](https://github.com/eliottcassidy2000/math/commit/888a5912a7d5bb54f1b0c6afc5655784ddd92e7f) and the shorter-head multiscale criterion. In the totient log distribution let T_Y=sum_(p>Y) X_p log[p/(p−1)], X_p independent Bernoulli(1/p). Suppose H→∞, H≤Y^(1−δ) for some fixed δ>0, and H/[log(H log Y)]²→∞. Condition on Y T_Y≥H. Write s for the exact tilt of Y T_Y whose mean is H. Then

    s=log(H log Y)+log log(H log Y)+o(1).

The conditional random measure on [0,∞) which assigns mass Y log[p/(p−1)]/H at s(p/Y−1) for each marked p>Y converges weakly in probability to mean-one Exp. In particular the rare discarded budget is carried by primes in a window of order Y/s just above the cutoff, even though the tail still has infinitely many occupied primes at much larger addresses.

## Proof

At tilt v, the local occupancy is exp(v a_p)/(p−1+exp(v a_p)), where a_p=Y log[p/(p−1)]. For v=log(H log Y)+log log(H log Y)+O(1), we have max exp(v a_p)/p=o(1) by the fixed power margin. Near the endpoint p=Y(1+y/v), a_p=1−y/v+O((1+y²)/v²+1/Y) and exp(v a_p)=exp(v−y+o(1)) on compact y-bands. Classical PNT by partial summation gives, with this normalization,

    K(v) ~ K'(v) ~ K''(v) ~ exp(v)/(v log Y),

where K is the log moment. For K(v) one subtracts the unmarked baseline; in the derivative formulas the extra powers of a_p tend to one in the main window. For tightness of the integrals on Y<p≤2Y use exp(v a_p−v)≤C exp(−y/2); past 2Y use exp(v a_p)−1≤v a_p exp(v a_p) and the reciprocal-square prime estimate. This tail is negligible for K and also for both derivatives. The formula for s follows by solving K'(s)=H. The same computation, with a compact continuous test in the local score, gives tilted weighted profile e^(−y)dy and variance O(H) for the total weighted sum.

To go back to hard conditioning, center the tilt instead at H+d, with d/√H→∞ and sd=o(H), possible by hypothesis. This changes the tilt by o(1) and does not move the local address at leading order. The tilted mass of [H,H+2d] tends to one. A fixed deviation of a compact normalized weighted test costs exp(−Ω(H)) under this tilt, by the positive independent product and the second-derivative bound O(H) for bounded test biases. Undoing the tilt across the window loses exp(o(H)), so the compact-test concentration survives. The full normalized budget tends to one by the same tilt and a Chernoff bound for a fixed fractional overshoot, yielding tightness. At the earlier unconditional cutoff Y=c log(1/h)/(h log log(1/h)), a fixed threshold T_Y≥εh is in this regime, with H=εhY. This profile is about the discarded tail itself; it is not a finite-derivative test or a proof of Erdős 50.
