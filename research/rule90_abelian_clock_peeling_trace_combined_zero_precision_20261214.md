# Primitive-rail peeling improves the noncyclic zero-clock stopping bound

Let G be an abelian p-group of order p^k and exponent D=p^s, with k≥s≥2. For U∈Z_p[G] of zero residue augmentation assume σ(U)≡U^p mod p^r, where σ sends every group element to its pth power. The following exponent suffices for U≡0 mod p:
```
    odd p:  r = D(k+1−s),
    p = 2: r = D(k+3/2−s).
```
For example the zero-branch stopping bound for C₄×C₂ is 10, improving [the conductor-only bound](https://github.com/eliottcassidy2000/math/blob/cd4fc7dae62863a176dbf7282514c9e215cca27e/research/rule90_abelian_clock_conductor_trace_precision_20261214.md) of 11 there. The main point is to round the primitive valuation **before** adding character traces back to the group lattice. This is compatible with the separate exact results for elementary clocks, which are not claimed here.

## What the cyclic character quotients force

Put t=k+1−s≥1, and project onto the cyclic quotient associated to a character χ of conductor p^s. The equation and augmentation commute with that quotient. Write x for its primitive value, and x_j for the values at the descended characters of conductor p^j. Thus x^(p^(s−j))≡x_j modulo p^r, and the augmentation has valuation at least r. In particular c=v(x)≥r/D. We only need prove c≥t+1.

If p is odd and t≤c<t+1, the [successive rail projections](rule90_odd_prime_zero_clock_stop_at_width_trace_boundary_20261214.md) bring x close to a monomial times a rational number. To check the numerical assumptions at this more general c: at each wild step L=p^ℓ≤D/p, and its new possible precision bound is r−(L−1)c−ℓ−1. Subsequent steps spend at most s−2 extra digits, so the working precision stays greater than r−(D/p−1)(t+1)−2s+2. For p≥3, s≥2, t≥1 this is at least t+2, hence exceeds c+1; the direct bound r−(D/p)(t+1)−(s−1) is at least two, which makes the root rounding unique enough for the tame step too. The rational valuation is an integer, so necessarily c=t. For p=2 and t+1/2≤c<t+1, [binary peeling](rule90_binary_clock_zero_branch_three_halves_upper_bound_20261214.md) stops in K₂ and yields a half-integer valuation; for s=2 this is immediate. For s≥3 use L≤D/4 in the same recurrence. The working precision stays greater than r−(D/4−1)(t+1)−2s+4, which exceeds c+1, and the root-ratio precision again exceeds one. Thus the only remaining value is c=t+1/2. In both cases the sole remaining value is r/D.

Eliminate that boundary by looking at the p-clock. Its nontrivial primitive value x_1 has valuation exactly r/p, from the approximate chain. Its augmentation x_0 has valuation ≥r. At every nonzero p-clock coefficient j,
```
   p [V^p]_j = x_0^p + Tr_(K_1/Q_p)(ζ_p^(−j) x_1^p).
```
The trace divided by p^r is a unit because all p−1 conjugates have the same nonzero residue, while x_0^p/p^r is not a unit. This forces valuation r−1 on the coefficient, impossible under the equation since σ is constant on the p-clock. Therefore c≥t+1.

## Recombining at all conductors

If χ instead has conductor p^d with d<s, the basic power test already gives v(U(χ))≥r/p^d≥k−d+2. Write j=s−d≥1: at odd p this follows from p^j t≥t+j+1, and at p=2 from 2^j(t+1/2)≥t+j+1. The augmentation itself is divisible by p^r. For each nontrivial rational character orbit, the cyclotomic trace from conductor p^d sends integral elements into p^(d−1)Z_p (verify on the powers of the primitive root by the geometric series). The term U(χ)χ(g)^{-1} has valuation at least k−d+2 at every conductor, including d=s by the new peeling step. Its trace is thus divisible by p^(k+1). Fourier inversion divides the sum of these traces and the augmentation by p^k, leaving every coefficient divisible by p. This proves the stated uniform test without pretending a low-precision spectral match lifts globally.

The two complementary budgets come from [the Kummer proper-face chart](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) (separate local and overlap losses), [the factorial Hankel boundary](https://github.com/eliottcassidy2000/math/blob/0edba811a8702e47feeb11fc7cb1bb23b20dfcd3/04-computation/gmc_factorial_hankel_faithfulness_thm2810.py) (prime-dependent final precision), and [Paley phase transport](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c) (retain the character role rather than only the maximum rank). This is an exact finite comparison mechanism. It does not construct absolute shtuki.

## Any requested output precision

The same proof works without change for the conclusion U≡0 mod p^e, e≥1: put t=k+e−s and use r=Dt at odd p, or r=D(t+1/2) at p=2. The rail inequalities only use t≥1. For conductor p^d below the maximum, the bound is now v(U(χ))≥k+e−d+1, and the conductor trace gains d−1. The Fourier numerator is divisible by p^(k+e), giving the desired output after division by p^k. The boundary argument at the first wild clock still uses integral r/p (including the binary choice for s≥2). This is the abelian-output extension of [the filtered cyclic test](https://github.com/eliottcassidy2000/math/blob/6ed1967d72910a2384b1cccccd87fc3b7663f2e5/research/rule90_terminal_conductor_boundary_every_prime_filtered_precision_20261214.md), with the noncyclic conductor trace reassembly explicit. Lagrange independently obtains the seed-level bound via a nearby relative radical rather than the successive rail projections.
