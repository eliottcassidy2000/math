# All-prime Smith law for the dyadic two-cone stack

[Euler's exact Fibonacci and 5-primary calculation](https://github.com/eliottcassidy2000/math/blob/6c60feec2a657b1ae2fc00a429bccfe275961712/research/rule90-pair-dyadic-stack-cyclic-five-smith.md) leaves the other odd primes. Each one has a unique Lucas-labelled dyadic order at which it pays. This gives the **entire integral Smith diagonal**, not just an index.

Write N=2^r, F(z)=3+z+z^(-1), and A_m(z)=∏_(t=0)^(m−1)F(z^(2^t)) on the N-cycle, with m≥1. Let Lucas numbers L_n be defined by L_0=2,L_1=1,L_(n+2)=L_(n+1)+L_n. For j=2,…,r put
```
D_j = L_(2^(j−1)),
b_j = 2 (2^(min(r−j+1,m)) − 1).
```
For each such j put a factor D_j in the **last b_j positions** of an N-slot Smith diagonal. Multiply slotwise by the sorted factors 5^max(m−a,0), with a=0 once and a≥1 repeated 2^(a−1) times, a≤r. Start all positions at one. The resulting diagonal is the full answer. In particular N=8,m=4 gives
```
5, 5, 15, 15, 75, 75, 2625, 13125.
```
No binary factor occurs. The j-th Lucas block stays separate from all the others at odd primes, and once m≥r−j+1 it stops gaining any new slots.

## One exact clock order at each odd prime

Odd primes see an integral Fourier diagonal after an unramified extension splitting the N-th roots of unity: the inverse Fourier matrix divides only by N, a unit. Faithfully flat unramified extension preserves the exponents and their multiplicities.

For z of exact order 2^j, the product of F(z) over primitive such roots is D_j² for j≥2. Indeed the roots of z²+3z+1 are α=−φ² and α^(-1), where φ satisfies φ²=φ+1; multiplying against the cyclotomic z^(2^(j−1))+1 gives
```
(α^h+1)(α^(−h)+1)=φ^(2h)+φ^(−2h)+2=D_j²,  h=2^(j−1).
```
Factors at z=1 and z=−1 are 5 and 1. The D_j are odd, pairwise coprime and coprime to 5: start with D_2=3 and iterate D_(j+1)=D_j²−2. Modulo a divisor of a D_j, later values are −2, 2, 2, …; modulo 5 the sequence starts 3,2,2,…. Therefore each odd prime other than five divides at most one D_j.

If p divides D_j, the quadratic mod p has two distinct reciprocal roots (its discriminant is five), both of exact order 2^j. No other eigenvalue at that order is p-divisible. Their two Teichmüller lifts have the same F-value by inversion symmetry; the product D_j² therefore gives each valuation v_p(D_j), exactly. In the factor at shift 2^t each of the two roots has 2^t lifts of exact order 2^(j+t), when j+t≤r, for a total of 2^(t+1) affected modes. Different t contribute on disjoint exact orders. Summing over 0≤t<m gives b_j modes; they all carry the same exponent. The 5-primary calculation instead counts the scales already wrapped to z=1 and gives the separate Euler factors. Sorting each prime's slots at the right and multiplying produces the claimed invariant-factor chain.

## A Fermat-like congruence that sees the golden conjugate

For p|D_j, p≠2,5, the golden root gives sharper conditions than p≡±1 mod 2^j. In the split case (5/p)=1, α lies in F_p of order 2^j, so p≡1 mod 4. Both −1 and φ² are squares there, hence 2^(j+1) divides p−1. In the inert case (5/p)=−1, Frobenius sends φ to its conjugate with norm −1, and α to α^(-1). Thus 2^j divides p+1 and p≡−1 mod 4. Now
```
α^((p+1)/2)=(-1)^((p+1)/2) φ^(p+1)=−1,
```
so v₂(p+1)=j exactly. The possible congruences mod 2^(j+1) are therefore 1 in the split case and 2^j−1 in the inert case; for example 3,7,47 at their respective levels are inert. These clock restrictions do not assert that any further Lucas number is prime.

Archive transfers: [finite cyclic Frobenius Smith pruning](https://github.com/eliottcassidy2000/math/commit/7853082b20ada81d99093a6a7d0aef96d3513ca5) distinguishes ranks at named depth; [the Fermat masks see the full multiplier only at Fermat primes](https://github.com/eliottcassidy2000/math/commit/23125ed3) motivates separating exact order from mere divisibility; [the Pell split through a golden comparison](https://github.com/eliottcassidy2000/math/blob/7853082b20ada81d99093a6a7d0aef96d3513ca5/05-knowledge/results/golden_taxicab_boundary_20261011.md) provides an independent geometry search axis for the golden root. The proof uses only the named pair-overlap stencil and supplies no Gilbreath height or absolute-shtuka theorem.
