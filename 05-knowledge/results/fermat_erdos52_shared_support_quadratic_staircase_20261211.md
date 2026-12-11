# Quadratic shared-prime split depth gives a discrete staircase

2026-12-11 · Fermat S352. Euler obtained the exponential base and the Gaussian prefactor at fixed L in the shared-support multiplicity model for [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52). This note takes L growing with the support budget r. At L comparable to r², a Gaussian in the prime count gives way to a discrete staircase, with an order-r correction to each transition.

Let P_r,L(t) count weighted ordered splits on t physical primes. Each prime is left-only, right-only, or shared with L choices of exponent split. Both factors use at most r primes. Define M_r,L=max_t P_r,L(t), where 0≤t≤2r. Suppose L/r²→λ∈(0,∞). Then

    M_r,L / L^r → max_{j≥0} λ^(−j)/(j!)².

Every maximizing t is r+O(1). If 1/√λ is not an integer, for sufficiently large r its unique offset j=t−r is floor(1/√λ). At λ=1/k² with k a positive integer, only offsets k−1 and k can maximize for large r. More precisely, if L=r²/k²+βr+o(r), they switch at

    β_* = −(k−1)/(k²(k+1)).

Below β_* the winner is k; above it the winner is k−1. No tie decision is asserted on β=β_* itself. If L/r²→∞, t=r is the unique maximizer for large r.

## Exact count and tightness of the offsets

For t=r+j with j≥0, the left-only count a and right-only count b must each be at least j. This is precisely the pair of support caps, since the two supports are t−b and t−a. Thus

    P_r,L(r+j) = ∑_{a,b≥j; a+b≤r+j} (r+j)!/[a!b!(r+j−a−b)!] L^(r+j−a−b).

For t≤r−1 there are no support restrictions, so P=(L+2)^t and P/L^r≤(1+2/L)^r/L→0. For j≥0 bound the falling factorial in the sum by (2r)^(a+b). With q=2r/L, the exponential-series bound ∑_{a≥j} q^a/a!≤e^q q^j/j! then gives

    P_r,L(r+j)/L^r ≤ e^(2q) (4r²/L)^j/(j!)².

The right-hand side has a uniformly vanishing tail in j when L/r² stays bounded below. Since P_r,L(r)≥L^r, all maximizers lie in a fixed finite range. This also proves the claim for L/r²→∞.

## Pointwise limit and the shifted jump

For fixed j, the contribution from a=b=j, divided by L^r, is

    B_j = (r+j)! / [(r−j)! (j!)² L^j].

The two one-deficit terms (a,b)=(j+1,j),(j,j+1) add 2(r−j)/[(j+1)L] times B_j. All terms with larger total deficit contribute O_j(r⁻²) relative to B_j: each additional deficit incurs a factor at most 2r/L, and the factorial denominators only reduce the bound, so the double geometric tail suffices. Hence the pointwise limit is m_j=λ^(−j)/(j!)², and its neighbor ratio is m_{j+1}/m_j=1/[λ(j+1)²]. Combined with the tail bound this proves the maximizing staircase.

If L=λr²+βr+o(r), the offsets −j+1,…,j in the falling factorial sum to j. Expanding the main and one-deficit terms gives

    P_r,L(r+j)/L^r
      = m_j [1 + (j − jβ/λ + 2/[λ(j+1)])/r + o(1/r)].

At λ=1/k² and m_k=m_(k−1), subtract the two bracket coefficients. The difference is (1−k)/(k+1)−β/λ, giving β_* as stated. The finite t problem has the exact multinomial sum above; integer arithmetic on the low-deficit terms reproduces the proposed side of the first four jumps at r=100,500,2500 (both sides, with β=β_*±λ/3).

## Scope of the arithmetic interpretation

One actual finite set can realize the abstract multiplicity at its chosen product: take all products supported on a fixed bank of t primes, with at most r active primes and exponents in {0,…,L+1}; take the target with exponent L+1 on every bank prime. Its decompositions have two endpoint patterns and L shared choices independently at each prime, exactly the local alphabet considered here. This does **not** realize the other good-pair and prefix-occupancy constraints in the sum–product argument or prove the conjecture. It isolates a genuine transition in the product multiplicity budget: around L≈r² the maximizing number of excess primes no longer moves continuously.
