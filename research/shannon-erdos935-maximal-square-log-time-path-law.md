# Large-square loss is a single pulse on the logarithmic width clock

This extends [Lagrange's rare-event maximum law](https://github.com/eliottcassidy2000/math/blob/0a9a13038dbbb0277d2504d51192d73a8d7fe778/research/lagrange-erdos935-maximal-square-rare-event-law.md) from a scalar maximum to the whole marked path on any fixed logarithmic width window. Take K→∞, K≤X^(1/4), n uniform in [X,2X), and let B(n,k) be the log mass of primes p>k having valuation at least two in the interval product. For fixed L>0, form the right-continuous path

    C_X(t) = B(n,floor(K exp(t)))/(2 log K),      0≤t≤L.

Write A_X for the event that the path is somewhere positive. Then

    (log K) Pr(A_X) → 1+L.

Conditional on A_X the path converges in the Skorokhod J1 topology to a single height-one pulse. Its entry time τ has an atom of probability 1/(1+L) at zero and density 1/(1+L) on (0,L). Independently, the uncensored lifetime after entry is exponential of rate one. The observed pulse is restricted to [0,L].

In particular for any fixed 0≤t_1≤…≤t_r≤L,

    (log K) Pr(C_X(t_i)>0 for every i) → exp(t_1−t_r).

It is the distance between the first and last read, not the number of reads, that governs this event.

## Marked pair intensity

A p-square at offset i enters at width max(K,i+1) and leaves at width p. Start with primes K<p≤AK, where A>exp(L) is fixed, and write u=(i+1)/K, v=p/K. It contributes on the window only if 0<u≤exp(L) and max(1,u)<v. For fixed A the single-mark intensity, multiplied by log K, converges to

    1_{0<u≤exp(L), max(1,u)<v≤A} du dv/v².

This follows by counting actual starts for each p and i: their density is 1/p²+O(1/X). Then use the prime number theorem in p/K and the offset Riemann sum. Distinct p have two-mark probability in total O_A((1+K⁴/X)/log² K) by the squared-prime CRT bound in Lagrange's note. At one prime only one offset is possible. Valuations above two may be discarded for the path law: counting actual multiples of p³ over the window gives total probability O_L(K Σ_{p>K}1/p³)=o(1/log K). The remote primes p>AK are visible on at most O_L(K Σ_{p>AK}1/p²)=O_L(1/(A log K)) starts, using the actual multiple count up to 3X, so A can tend to infinity after the limit.

A single retained mark produces a pulse of height log p/log K tending to one, starting at log max(1,u) and ending at log v. Except on measure-zero endpoint boundaries the pulse map is continuous in J1. This proves path convergence against bounded continuous tests conditional on non-emptiness, and also validates ordinary fixed-time joint events (the initial atom is exactly a pulse already present).

## Entry and lifetime separate

Put τ=log max(1,u) and d=log(v/max(1,u)). For 0<u≤1 the du integral has mass one, τ=0, and dv/v²=e^(−d)dd. For 1<u≤exp(L) write u=e^τ, v=e^(τ+d), whose two-variable Jacobian gives du dv/v²=e^(−d)dτ dd. In both cases d>0. Thus the unnormalized entry measure is the unit atom at zero plus Lebesgue measure on (0,L), independent of an exponential lifetime; total intensity 1+L. To span prescribed times the integral is exp(−t_r) + ∫₀^(t_1) exp(τ−t_r)dτ = exp(t_1−t_r). All assertions concern a rare law over starts at fixed width scale, not the exceptional all-starts bound for Erdős 935.
