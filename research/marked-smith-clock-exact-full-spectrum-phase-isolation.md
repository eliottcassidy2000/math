# Exact phase isolation for the full marked Smith spectrum

The [cyclic phase selector](https://github.com/eliottcassidy2000/math/blob/29c61378bbbd0ce188b773f40b1c17dc8126aa63/research/marked-smith-clock-isolated-cyclic-phase-moments.md) isolates a given moment at specified phases. One can make every *other* phase invisible to the entire Smith spectrum, while still prescribing the first distinguishing moment at the visible phases. Fix L≥3, a pair ±s mod L, and m≥2 (if m is odd, exclude the midpoint of an even cycle). There are two orders with a common primitive integral mark in a single number field such that:

- outside ±s their full Smith spectra agree at every power and every prime;
- at ±s their first m−1 moments agree and the m-th differs, at one chosen prime.

## Flat weights give exact spectrum selectors

For a zero-sum integer pulse v on the L-cycle, use weights B+a v_i, with B≥2m and a=0,…,m. A centered Smith multiset at phase r gives the Laurent polynomial
```
P_(a,v)(r;z) = Σ_(cyclic windows I of length r) z^[a Σ_(i∈I) v_i].
```
Its coefficients are the integer multiplicities, so vanishing of a signed polynomial is exactly equality of the entire multiset, not just a moment claim.

For **even m**, take the opposite spikes v_d=e₀−e_d, 0≤d≤floor(L/2). For 0≤r≤floor(L/2) one has
```
P_(a,v_d)−P_(a,0) = min(r,d) (z^a+z^(−a)−2).
```
There are min(r,d) windows seeing just each specified spike. Take the same second difference in d as in the previous selector (first difference at the maximal phase). It leaves the displayed Laurent factor at r=s and zero at every other start-length phase in this half. Complementation gives the same factor at the opposite phase.

For **odd m**, use spikes v_d=(1,1,−2) at (0,1,d) and subtract P_(a,−v_d) from P_(a,v_d), using zero at d=1. Set T_a(z)=2(z^a−z^(−a))+(z^(−2a)−z^(2a)). Any single pulse contributes its own antisymmetric monomial; a two-spike interaction corrects the sum by −T_a, because the missing spike is its negative. A three-spike interaction corrects by 2T_a. The same window incidence counts as the earlier selector therefore give exactly T_a(z)·1[r<d] on 1≤r≤floor(L/2). The first difference in d leaves T_a(z) at s and zero elsewhere in that half. Complementation reverses sign. The midpoint is not eligible for odd m since its Smith multiset is symmetric.

Now sum the selected Laurent polynomials over a=0,…,m with weights (−1)^(m−a) binom(m,a). At a visible phase put z=e^t: the d-th derivative at t=0 is the pulse's d-th moment times the finite difference of a^d. It vanishes for d<m and is nonzero at d=m, since the even factored expression has m-th derivative 2a^m and the odd one has 2(2+(−2)^m)a^m. At every other phase the polynomial is identically zero even *before* this finite difference. I checked 2,561 phase instances for L=3,…,13 and m=2,…,8 by comparing Laurent coefficients and then exact integer moments.

## Turn the flat weighted lattices into orders

Flat pulse weights need not give a ring directly. Apply the [congruence-order construction](https://github.com/eliottcassidy2000/math/blob/11da2202bd22b61a6c93f81407dcbe594f5d1700/research/marked-smith-clock-first-fourth-order-in-reduced-orders.md) in cycle length L. Write R=Z[x] with x^L=p^(LB), and let I=p^M L_w⊂R be the scaled weighted lattice, where M is a common large integer. The lattice is an R-module by the cyclic weights and contains R before scaling, so I is an ideal containing p^M R. On the congruence order {(a,a+b): a∈R,b∈I}, use a mark (c x,c' x), with c and c' p-adic units congruent modulo p^M. The off-diagonal term of every power is removed by the integral source change b↦b+((c/c')^k−1)a. Thus the Smith clock is the desired cyclic block plus the same R block. Positive and negative parts of the Laurent selector have equal numbers of blocks, so the extra clocks cancel exactly. Choose all c,c' from distinct positive integers congruent to 1 mod p^M. The mark then generates the product rational algebra by CRT on the disjoint polynomials X^L−c^L p^(LB).

For the single-field realization choose a prime p≡1 mod L so this local algebra is split. Use the [Eisenstein approximation transfer](https://github.com/eliottcassidy2000/math/blob/3226b6021d3d8eb244f71edba23e268e759b1741/research/marked-smith-clock-arbitrary-order-single-number-field.md): approximate the polynomial of the separated mark sufficiently closely at p while imposing Eisenstein at another prime. Its roots in Q_p are individually close to those of the separated mark. Their coordinatewise ratio to the old mark is inside 1+p times both prescribed local orders when the approximation is close enough, since the orders are full lattices and the old mark has no zero coordinate. The ratio is an order unit in both orders. Multiplication by each power of this unit is an integral invertible factor, preserving every Smith exponent. Glue both local orders to the same maximal order away from p. The resulting common integral root generates the number field and realizes the exact phase assertion. This is a scalar marked-order comparison, not a claim about Project 11's actual quotient.
