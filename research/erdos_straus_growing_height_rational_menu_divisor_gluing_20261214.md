# Short Type II banks: divisor gluing allows a growing rational height

**Theorem.** Fix an integer m≥4 and a constant c<2/log 2. On every row 1≤Y≤K choose a nonzero reduced signed rational u/v, v>0, of height max(|u|,v) at most H. Assume a prime p>mK² satisfies vp≡u mod mY−1 on that row. Allow the menu and all choices to depend on K. If

    H ≤ exp(c log log K · log log log K),

then the total number of short Type II solutions is at most (1+1/m)K+o(K), uniformly over the total assignments. In particular this holds for H=(log K)^A for every fixed A. For m=4 the coefficient is 5/4, still attained by the single label −4 on appropriate prime progressions. This is a result for totally labeled windows, not a bound for arbitrary primes or a solution of Erdős #242.

This extends [Euclid's finite-menu gluing theorem](https://github.com/eliottcassidy2000/math/blob/c654d72463bc37f8d992a2d77c8c362f4d2110b4/research/erdos_straus_finite_rational_menu_rigidity_20261214.md). The [divisor symmetry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/df16e354ad5a544700f49a059df488c3d820f248/concepts/divisor-symmetry-unit-quotient/README.md) suggests keeping the divisor certificate rather than only its visible prime factors. Here the witness that two labels match can be composite.

## 1. Use one composite anchor and a moving divisor

Write D_Y=mY−1 and T=2H² (round H up to an integer if needed). If two rows share a divisor d>T, their labels coincide. Cross-multiplication modulo d shows d divides the integer u_i v_j−u_j v_i, whose absolute value is at most T. No denominator inversion is necessary.

Take q to be the least integer >T that is 1 modulo m. All rows with q|D_Y therefore have one label ρ*. They exist when q≤K, as holds for the range in the theorem. If a row has a divisor d in (T,K/q], then gcd(d,m)=1. The least positive row solving mY≡1 modulo lcm(d,q) is at most dq≤K. This relay row has a valid label by totality, and it identifies the given row's label with ρ*: use d on one side and q on the other.

For D_Y>T, order its prime factors with multiplicity and multiply until the partial product first exceeds T. If all factors are at most K/(qT), the resulting divisor is at most K/q. Therefore every row not captured by the anchor has D_Y≤T or has a prime divisor ℓ>K/(qT). In the second case write D_Y=aℓ with a<mqT. Counting generously without imposing the residue mod m gives

    number of exceptional rows ≤ O_m(T) + sum_{a≤mqT} π(mK/a)
                               = O_m(T + K log(2H)/log K).

The last estimate uses the elementary Chebyshev upper bound for π and the fact that H=K^{o(1)}; hence log(mK/a) is uniformly comparable to log K here. No estimate for the distribution of smooth numbers is needed. This row-count conclusion in fact holds for any subpolynomial height; the height restriction in the theorem pays for witness multiplicity next.

## 2. Uniformly charge the witnesses, not just the exceptional rows

Use the [short Type II parametrization](https://github.com/eliottcassidy2000/math/blob/1980bf7a5efc812c131e4b10d79b9bc8f62392d5/research/ramanujan_erdos_straus_short_type_ii_continued_fractions_prime_banks_20261213.md): an actual witness gives a unique candidate (a,b,h) of positive integers, gcd(a,b)=1, Y=abh, and

    va + ub = j(mabh−1).

Use [Fermat's square-divisor-ray classification](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md). Its cutoff is uniform O_m(H³) on all rows outside the rays, since in the bounded-ah case ah=O_m(H), |j|=O_m(H), and, unless the coefficient vanishes, b=O_m(H²); the reflected case is identical. All witnesses on rows at or below that cutoff contribute O_m(H⁹) using only the trivial Y² bound on pairs (a,b). This is negligible at the stated heights. Beyond the cutoff every witness belongs to a ray.

There is at most one zero-quotient ray per row. A nonzero family requires the negative sign and one of |u|,v equal to one. In the other coordinate Q=max(|u|,v)/m must be integral. Its rays are indexed by a²|Q. Thus each remaining exceptional row has at most 1+τ(d_Q) candidates, where d_Q is the maximal integer with d_Q²|Q, hence d_Q≤√H. This is a local bound for whichever label that row uses, so the size of the menu never appears.

For completeness the elementary uniform bound is

    log max_{n≤X} τ(n) ≤ (log 2 + o(1)) log X/log log X.

Split prime factors at y=log X/(log log X)³. The primes up to y contribute at most y·O(log log X)=o(log X/log log X) to log τ. Above y the total exponent mass is at most log X/log y, and exponent e contributes at most e log 2 since e+1≤2^e. Taking X=√H at the largest allowed H shows τ(d_Q)≤(log K)^{c log 2/2+o(1)}. Multiplying by O_m(T+K log(2H)/log K) now yields o(K) because c log 2/2<1. Bounded or smaller heights are covered by the same uniform majorant.

Finally count the common label ρ* over all K rows to bound its contribution. Its zero-quotient slope is at most 1. When a family of square-divisor rays is also present, the zero-quotient slope is 1/(mQ), and the additional slope is d_Q/Q. Indeed each ray contributes φ(a)/Q and the sum over a|d_Q is d_Q/Q. This is at most 1+1/m, with equality at Q=1. Counting residues in each ray's coprimality progression gives an additive O(H²) uniformly, for example by allowing an error at most a for each a|d_Q. The bounded nonray rows have already been charged in the O_m(H⁹) term. Adding the exceptional contribution proves the theorem.

## Scope boundary

The relay row must carry a label; deleting it can sever the argument. A subpolynomial height by itself still gives row dominance, but the proof of a witness-density bound above the stated height range would need more than the worst-case divisor count. Likewise the existence of many short Type II witnesses **along a deliberately labeled prime bank** does not force even one for arbitrary primes.
