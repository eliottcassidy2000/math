# Smooth exponent gates discard five squared primes even on the Chowla boundary

[Neményi's hard interior cancellation](https://github.com/eliottcassidy2000/math/blob/20e942593c2f76c2b745d30b6fda6eff08f83054/research/hardy-littlewood-chowla-squareful-interior-cancellation.md) deletes every interior modulus with three distinct squared prime factors. On the hard boundary this is false. If the cutoffs defining the tail are averaged smoothly inside their allowed *exponent slack*, then five distinct squared primes suffice to discard the modulus everywhere, with a total absolute contribution O(X/log X). No estimate on the sign of Liouville is used for that bound.

## Smoothing and the gate

Use the setting and the uniform hard cutoffs of the [balanced-root criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md). Under Dirichlet GRH, choose short compact intervals of exponents for the two lower divisor cutoffs and the product cutoff with fixed slack, keeping the minimum product exponent s>1 and maximum exponent <39/38. Average each of their sharp indicators against a smooth probability density supported in its allowed interval. The cited uniform o(X) estimates for the discarded sectors also apply to this average. Alternatively the calculation below is an unconditional statement about the smoothed sum itself.

Write L=log X, x=log u, y=log v for the two complementary divisors. At n the smoothed log weight is

    F_n(x,y)=(x+y)² ψ_0((log n−x)/L) ψ_2((log(n+2)−y)/L)
                      ψ_D((log(n(n+2))−x−y)/L),

where each ψ is the cumulative integral of the corresponding smooth density. On the relevant box 0≤x,y≤2L+O(1), every derivative of total order k is O_k(L^(2−k)), uniformly in n. This is where smoothing on exponent scale matters; smoothing on an O(1) log scale would not supply the factors L^(−1).

In the squarefree expansion, for a fixed odd q and a root of n(n+2) mod q, the root assigns each p²|q to one of the two endpoints, as in Neményi's note. Its difference operator subtracts 2 log p from the corresponding x or y. The coefficient is λ(q) times the product of all these finite differences applied at the named (log q_0,log q_2). If S is any set of k of the squared primes, expand the remaining differences trivially. Repeated integration of each selected difference along its step therefore gives the bound

    |coefficient| ≪_k 2^ω₂(q) L^(2−k) ∏_(p in S) log p,

where ω₂(q)=#{p:p²|q}. The full expansion is kept within each modulus; truncating individual square divisors here can destroy this cancellation.

## Absolute summation on the boundary

For q≤X^θ with fixed θ<1, each named odd root has O(X/q) starts and there are ≤2^ω(q) roots. For the moduli with at least k squared primes, bound the product over S by the sum over all k-subsets. Put w(q)=2^(ω(q)+ω₂(q)). The elementary harmonic estimate is

    Σ_(q≤X^θ) w(q)/q · Σ_(|S|=k, p²|q for p in S) ∏_(p in S)log p ≪_k L².

Indeed, for fixed S write q=m∏p² and use w(q)≤4^k w(m). The harmonic sum of w(m) is O(L²) by Euler factors: w(p)=2 and all higher powers of a prime carry weight 4. Summing over S costs a finite constant by Σ_p(log p)/p²<∞. Thus the absolute size is O_k(X L^(4−k)). At k=5 it is o(X).

For completeness, choose θ>2−s, possible with θ>37/38. Any supported term with q>X^θ has q=uv e², uv≪X^(2−s), hence e bigger than a fixed power of X. As n,n+2 are coprime, at least one of them has a square divisor with square root greater than a fixed power of X. Counting these n and applying Cauchy–Schwarz with the fixed divisor moments as in the balanced-root proof discards the whole contribution with a power saving. This discards whole moduli, not individual cube vertices inside a retained modulus.

One can therefore omit **all** modulus reads with at least five squared primes, independently of which roots are near a cutoff. The hard interior still has the better exact threshold of three. The surviving small-square-count Chowla estimate remains open. This is different from bounding the *size* of a modulus's square part or from the [unexpanded four-Möbius alternative](https://github.com/eliottcassidy2000/math/blob/7d99825ad774fed886b1a72c696158c46971b2a7/research/hardy-twin-chowla-fixed-cut-four-mobius-dispersion.md).
