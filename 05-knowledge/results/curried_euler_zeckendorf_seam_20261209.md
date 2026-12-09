# Curried Euler products: ternary digits and a Zeckendorf seam

This extends the repository's [curried packet functional](../hypotheses/HYP-3002-lrc14-curried-packet-functional-tower.md), [summand/multiplicand separation](../../07-reflections/summand-multiplicand-farey-basis-merge-codex-s171.md), [Zeckendorf carry chambers](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) and [signed relational moments](relational_circuit_reciprocity_6_12_24_20261209.md). The exact new object here is the ratio introduced by one cut in the Zeckendorf expansion of every prime valuation. It is not a new Euler product for an unrelated arithmetic function or a zero-free argument for zeta.

## Two ternaries with different dependence

An Euler product first separates distinct prime valuations. Inside one valuation write e=d+3q. Then curried evaluation x^d times (x³)^q has d in {0,1,2}, freely reusable at each position:

    1/(1−x)=(1+x+x²)/(1−x³)=∏_(j≥0)(1+x^(3^j)+x^(2·3^j)).

For Re(s)>1 set x=p^(−s). The j-th Euler layer is ζ(3^j s)/ζ(3^(j+1)s): its independent local digits are the exponents of a cube-free multiplier raised to 3^j. The product telescopes. There is no interaction between ternary places. The same is true for other ordinary radices.

For a Zeckendorf expansion use F_2=1, F_3=2 and forbid adjacent nonzero bits. Fix a cut between F_k and F_(k+1), k≥2. Before receiving the right side, store the *function* of its first bit b, not its value at just one b:

    left-context response(b) = L_k − b L_k^1.

Here L_k is the weighted sum of legal left words and L_k^1 the portion ending in 1. This is currying a boundary-dependent evaluation. When the right state arrives, uncurrying gives L_k R−L_k^1 R^1. The three allowed pairs 00,01,10 give a genuine **three-term sum**, not three independently reusable digits: 11 is forbidden. The compatibility matrix [[1,1],[1,0]] has rank two. One scalar one-term factorization cannot implement this seam for arbitrary boundary weights. Across m independent primes the interface matrix is its m-fold tensor power with rank 2^m; prime-factorized messages are compact, while an arbitrary correlated message need not be. This rank statement does not assert a complexity lower bound for a specific scalar zeta evaluation. See [Ahlbach–Usatine–Pippenger](https://arxiv.org/abs/1207.4497) for ordinary arithmetic normalization over the Zeckendorf basis.

## Exact Euler factor created by forgetting the boundary

Use x as a weight per unit of exponent and let R_j(x) count legal finitely supported tails using indices ≥j. Zeckendorf uniqueness gives

    L_k=(1−x^F_(k+1))/(1−x),
    L_k^1=x^F_k (1−x^F_(k−1))/(1−x),
    R_(k+1)^1=x^F_(k+1) R_(k+3).

For example L_k represents exactly all exponents from 0 to F_(k+1)−1. Boundary subtraction and the full series 1/(1−x) imply, with a=F_(k+2), b=a+F_(k−1),

    Q_k(x) := (1−x^F_(k+1)) R_(k+1)(x)
            = 1+(x^a−x^b) R_(k+3)(x).

Q is exactly the overcount factor from letting the two halves act independently. Its first erroneous weight is x^a, coming from selecting F_k and F_(k+1) together, the pair which would carry to F_(k+2). The first correction to this erroneous tail is −x^b. Compare the repo's [8+13→21 marked carry](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md).

Let C_k(s)=∏_p Q_k(p^(−s)). For Re(s)>1 it is the split Euler product divided by ζ(s). Equivalently if D_k(s) counts integers for which every prime exponent has a Zeckendorf expansion using only indices ≥k+1, then C_k(s)=D_k(s)/ζ(F_(k+1)s). The local expansion, sharpened through the first three extracted factors, is

    Q_k(x)(1−x^a) / [(1−x^b)(1−x^(2a))]
        = 1 + x^(a+b) + O_k(x^(a+b+1)).

Indeed R_(k+3)=1+O(x^F_(k+3)), with F_(k+3)>b, and expanding the displayed rational expression gives the claim. Thus

    C_k(s) = ζ(as) / [ζ(bs) ζ(2as)] · G_k(s),

where the Euler product G_k is absolutely locally uniformly convergent and holomorphic on Re(s)>1/(a+b). All its real factors are positive; there it is nonzero on the positive real axis by absolute convergence. Consequently C_k has a simple pole at 1/a and simple zeros at 1/b and 1/(2a), in this continuation; other zeta arguments in these assertions are positive and different from 1. The absence of real zeta zeros on (0,1) follows immediately from the alternating eta series ([standard representations](https://dlmf.nist.gov/25.2)). The first cut k=2 thus gives scaled zeta factors ζ(3s)/[ζ(4s)ζ(6s)], and its next local scale is 7.

There is a recursive Euler-transform rule for deeper corrections. Write Q_k(x)=∏_(n≥1)(1−x^n)^(−e_n) formally. The integers e_n are obtained by peeling off the first nonzero term of the residual series, or by Möbius inversion of n[x^n]log Q_k = sum_(d|n) d e_d. Here e_a=1, e_b=−1, e_(2a)=−1, e_(a+b)=1, with other e_n through a+b zero. Extract any finite set of initial scales through N: the residual then starts at degree N+1 and the new Euler product converges for Re(s)>1/(N+1). These agree on overlaps and give a meromorphic continuation of C_k to Re(s)>0. This does not establish a natural boundary, a location of nonreal zeros, or any new fact about the zeros of ζ.

For fixed real σ>0 and k growing, once the original product converges, one also has log C_k(σ) ~ 2^(−σF_(k+2)). Indeed (Q_k(x)−1)/x^a tends to 1 uniformly on 0<x≤2^(−σ), using 1≤R_j(x)≤1+x^F_j/(1−x). The p=2 term dominates the sum of p^(−aσ); the remaining primes are bounded by summing over all integers at least 3. This quantifies the seam loss even though the curried boundary state cannot be removed exactly.

## The signed second moment of the two sides

For real s>1 sample n with probability n^(−s)/ζ(s). The prime valuations are independent geometric variables. Within a prime, draw independently from the two individually legal half-word distributions before gluing. Let u=L_k^1/L_k and v=R^1/R, with x=p^(−s). Conditioning on no 11 gives the genuine local Zeckendorf law. Its normalization is 1−uv=1/Q_k(x), and its adjacent bit covariance is

    Cov(left_boundary_bit,right_boundary_bit)
       = −uv(1−u)(1−v)/(1−uv)².

Distinct primes have zero covariance under the Euler law; adjacent Fibonacci places inside a prime have a strictly negative covariance. This is the earlier signed-moment distinction in a literal model: keeping a boundary response allows the three legal channels to compose, while an unsigned one-number marginal loses the forbidden joint state. Neither this nor ordinary currying proves a tournament triple-child transfer; for that, the boundary messages have to be realized by actual tournaments.

Finite check: enumerating legal tail words through degree a+b for cuts k=2,...,10 gives the claimed first four residual scales. The exact seam identity supplies the proof for all k.
