# Matching the subexponential sieve scale for closed clocks

Ordered session 190/223 · directory 000149-inner-product-not-in-ac0-parity (manifest-only scope). Independent refinement of 148. The closed-clock count satisfies
C(x) ≤ x exp[−(1/2+o(1))√(log x log log x)].
Here the coefficient is an upper-bound exponent, not a claim of asymptotic sharpness.

Take L=log x, Y=log y=√(L log L), u=L/Y and s=log u. The large-activated-prime tail from 148 is O(x/(√y log y)), with exponent −Y/2. For the smooth part choose α=1−s/Y. Rankin gives log(Ψ(x,y)/x)≤−us+log ∏_{p≤y}(1−p^−α)^−1.

We show the last log is O(log log y+u). The squared terms are uniformly summable since α→1 and can be taken ≥3/4. For the linear term, set δ=s/Y. For p≤exp(1/δ), p^δ≤e and Mertens bounds the weighted reciprocal sum by O(log log y). For larger p, split into bands k<δ log p≤k+1 with k≥1 up to floor(s). Chebyshev's estimate plus partial summation shows Σ1/p over each such band is O(1/k): for A=e^{k/δ},B=e^{(k+1)/δ}, use π(B)/B+∫_A^B π(t)t^−2 dt=O(1/log B+log((k+1)/k)). The weighted sum in the band is O(e^{k+1}/k), and the total O(e^s)=O(u). Hence the product contribution is o(us). Now
us=(L/Y)·(1/2 log L−1/2 log log L)=(1/2+o(1))Y.
Both alternatives pay exponent (1/2+o(1))Y, proving the improved bound.

This is the natural square-root-log scale of a competition between multiplicative-height payments and smoothness. It contrasts with arbitrary fixed-wheel Gilbreath tests: the cutoff grows with the queried height, and both omitted primes and retained prime factors are charged. Old roots include 1/8-wedge height vs carry, smooth divisor/Ferrers boundaries, and the all-depth prime-order clock. No equivalence to a computational complexity conjecture, Collatz or Fermat primes follows.