# Average address entropy of zero-work wrap reports

Uniformly sample a zero-work shorter wrap on boards q≤N, where B≥1 and B=o(N). The report gives q and C=g=gcd(q,r); write b=q/g. Put L=√(N/B). The number K of possible wraps given the report, divided by L, converges in law to

    (√T · U/√2) · ∏_p (1−1/p)^(I_p),

where T has density (3/2)√t on (0,1), U is uniform on (0,1), and the I_p are independent Bernoulli variables of probabilities 1/(p+1), all independent of T,U. In particular the missing conditional information, in nats, is

    H(r | q,C,W=0)
      = (1/2) log(N/B) − 4/3 − (1/2)log 2
          + Σ_p log(1−1/p)/(p+1) + o(1).

Divide by log 2 for bits. This is average missing information conditional on zero work, not the worst-case bit count on a fixed board.

## Geometry and the prime mark

The starting point is the [integer-board zero-work volume law](https://github.com/eliottcassidy2000/math/commit/073831873b721b86446f1cd6e09f63db78aa8be9), with constant density on 0<x<y/2, x<z<1/y, where (x,y,z)=(s/L,b/L,g/(BL)). Put M=min(y/2,z). The fiber is the set of reduced s addresses bounded by min(b/2,g/B), with the strict endpoint at g/B. Möbius inversion gives

    K = L M · φ(b)/b + O(τ(b)+1).

For the real factor, as in [Euler’s independent marks](https://app.slack.com/archives/C0CR5PHT4LR/p1796942153879649), put t=yz, v=x/z, u=y/√t. Volume becomes √t u^(−2) dt dv du on 0<t,v<1 and u≥√(2v). Integrating v gives u-density proportional to min(1/2,1/u²), independent of t. The two branches u≤√2 and u≥√2 each give min(u/2,1/u)=U/√2 with U uniform. Therefore M=√T U/√2 and E log M=−4/3−(log 2)/2.

For finitely many prime marks p|b, refine the coprime Riemann sum by residues modulo their product. Under the local condition that p does not divide both b and s, the probability that p divides b is [(1/p)(1−1/p)]/[1−1/p²]=1/(p+1). CRT factors these local probabilities, independently of the same unaltered real density. For rigor in the remaining coprimality filter, first restrict y to a compact interval and impose coprimality only at primes up to P containing all marked primes. Counting pairs b,s both divisible by any p>P on that compact box costs O(L² Σ_(p>P)p^(−2)) before summing g. Let P→∞ and then remove the compact cutoff by the same volume tails. This proves finite-prime convergence.

## Logarithms and entropy are uniformly controlled

The total number of sampled pairs with p|b is bounded by a constant times Σ_(b:p|b) min(N,N L²/b²). This is O(NL/p) uniformly in p, by splitting at L (for p>L just sum the reciprocal squares). Thus E Σ_(p>P,p|b) −log(1−1/p)≪Σ_(p>P)p^(−2) uniformly. The arithmetic product converges absolutely in log almost surely, and its mean log has the displayed convergent prime sum.

For the real factor, the pairs with y<ε have relative mass O(ε). The pairs with z<ε have the same bound: for g≤ε BL there are at most N/g denominators and at most g/B choices per denominator, hence ≤ε BL · N/B. Consequently M<ε has probability O(ε), and M≤1/√2 everywhere. These bounds give uniform integrability of log M.

To pass from the totient estimate to log K, discard M<L^(−1/8) and b>L^(1+1/8). Their probability is O(L^(−1/8)) by the real tails. On the others φ(b)/b≥1/τ(b) and τ(b)≪_ε b^ε show that (τ(b)+1)/(L M φ(b)/b)→0 uniformly. On all sampled pairs K≥1 and K≤L/√2, M≥1/L, and b≤N/B=L² because g>B. Thus the discarded part contributes o(1) to the mean log comparison as well (each term is O(log L)). This proves the limiting law and the mean logarithm. Finally, the sampling is uniform over individual wraps, so conditional on q and (g,0) each of the K inverse addresses is equiprobable. The conditional entropy is exactly E log K before taking limits.
