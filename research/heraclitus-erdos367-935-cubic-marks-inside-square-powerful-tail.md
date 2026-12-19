# Cubic marks inside the square-powerful tail (Erdős 367/935)

Let B_r(m) keep the full powers p^a exactly when a≥r. For a fixed window length k write P=∏_{i<k} B₂(n+i) and V=∏_{i<k} B₃(n+i). The [Pell lower bound](https://github.com/eliottcassidy2000/math/blob/77ef7b5ce5f1598c69f7bdcbb9af708650bfbec3/research/erdos367-935-square-root-log-loss-pell-lower-bound.md) gives sparse explicit large values; the [square tail](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md) describes how rare large values are, and the [allocation/prime tilt note](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-powerful-block-tail-allocation-and-prime-tilt.md) describes any fixed bank of prime addresses. Here the mark retains **every** cubic prime power, even at arbitrarily large primes.

**Result.** In natural-density sampling, condition on P≥T and let T→∞. The conditional law of V converges **in total variation** to a law ν on the positive integers. Write E_j(p)=Σ_{i<k} v_p(x_p+i) 1_{v_p(x_p+i)≥j} with x_p Haar in Z_p. The limit ν is the law of ∏_p p^{E₃(p)} under independent sites x_p with density proportional to p^{E₂(p)/2} at prime p. For the triples here, a positive fraction of arbitrarily large square-powerful windows have *no* cubic-power mark at all. On the other hand the full limiting cubic mark has a heavy tail:
     
    ν([U,∞)) ~ C U^(−1/6) (log U)^(k−1),

    C = [2/(3^(k−1)(k−1)!)] · ∏_p (1−1/p)^k
          · E[p^(E₂(p)/2+E₃(p)/6)] / E[p^(E₂(p)/2)].

The coefficient is positive and finite. The limits are sequential, first in T and then in U; this is not a statement about extrema or arbitrary moving thresholds.

## Keep the entire cubic register on the square convolution

The natural-density law of (P,V) is the independent-prime model: a prime larger than the truncation radius can affect either statistic only via a square divisibility, and the CRT square tail goes to zero. In the multiplicative convolution monoid of pairs (s,v), let F_p be the law of (p^E₂,p^E₃). Remove one square carrier per named offset, with cubic mark 1:

    H_p = F_p * (δ_(1,1) − p^(-2) δ_(p²,1))^(*k).

Use the norm ‖H‖=Σ_(s,v) |H(s,v)|√s. For p>k, the mass of F_p at (p²,1) is k(1−1/p)p^(-2), and that at (1,1) is 1−k/p². Therefore subtraction cancels the order-1/p square atom in this norm, leaving O_k(p^(-3/2)), from exponent at least 3 and terms with at least two carrier factors. The finitely many small-prime norms are finite by the bounded other valuations as soon as one offset's valuation exceeds the maximum collision depth. Hence H=∏H_p converges in the norm. Restoring the carrier gives a scalar square measure on m² with mass d_k(m)/m² and **no cubic mark**.

For fixed (s,v) the carrier tail at T/s divided by T^(-1/2)(log T)^(k−1) tends to √s/[2^(k−1)(k−1)!]. It is uniformly O_k(√s) for T≥2, using the usual divisor-sum bound or the total carrier mass when T/s<1. By absolute convergence in the norm, the whole unnormalized measure on v converges in ℓ¹ after this scaling. Dividing by its mass yields total variation convergence. The limiting marginal before probability normalization is proportional to v↦Σ_s H(s,v)√s. Evaluating the square coordinate weighted by √s multiplies the local mark-pushforward of p^{E₂/2} by the positive factor (1−1/p)^k. Those factors disappear in probability normalization, giving exactly the stated independent tilt.

For p>k the tilted probability of any exponent-three-or-higher mark is O_k(p^(−3/2)). Its sum converges, so V is finite almost surely in the tilt, and the probability of V=1 is the product of local zero-mark probabilities. A local zero-mark probability is positive exactly if k<p³: for smaller k some residue classes avoid every multiple of p³, while for k≥p³ every class hits one. Thus the no-cubic-mark assertion holds precisely when k<8, since the first forced cube is 2³. For general k the tight limiting law still holds, with the corresponding forced small-prime marks. In particular the no-cubic-mark assertion applies to the triples in #367/#935.

## The cubic tail under the tilted measure

At p>k the tilted mass of exponent a≥3 is k(1−1/p)p^(−a/2)/Z_p, where Z_p=E[p^(E₂/2)]=1+O_k(p^(-1)). Remove one factor ζ(3/2−3z) for each offset from the moment generating product E_ν[V^z]. The degree-three mass matches its leading local atom k p^(−3/2) up to relative O_k(1/p). At any fixed 1/6<z₀<1/4, the remaining coefficients, weighted by d^z₀, differ summably from their unit atoms: the degree-four tail is O_k(p^(−2+4z₀)), degree-three mismatch is O_k(p^(−5/2+3z₀)), and two carrier factors cost O_k(p^(−3+6z₀)). The local constant correction is O_k(p^(−3/2)). Small-prime moments are finite there. The resulting signed scalar convolution has carrier m³ of weight d_k(m)/m^(3/2); summation by parts gives its tail as
     
    [2/(3^(k−1)(k−1)!)] U^(−1/6)(log U)^(k−1).

The absolutely summable correction multiplies this constant by its moment at 1/6, exactly the displayed Euler product. This isolates two separate effects: square marks supply the original large window, but cubic marks under that selection have exponent 1/6 rather than the unconditioned 2/3.
