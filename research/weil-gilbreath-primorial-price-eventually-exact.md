# The one-short Gilbreath wheel price is eventually exactly the primorial

[Hardy's logarithmic staircase](https://github.com/eliottcassidy2000/math/blob/36e5ab34fc9950eaa5045f6455e9b9029b6d30f0/research/hardy-gilbreath-dyadic-sharp-primorial-price.md) forces (P=\prod_{p\le H+1}p) to divide the long gap when (H\le t<2H), and [Gauss's finite replay](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md) attains it through depth 131071. In that same all-wheel model, **B_min(t)=P for every sufficiently large dyadic block**. The argument does not supply an explicit threshold joining the existing checked range; it does not assert all depths.

## Keep one tenth of the band for a sieve

Use the right endpoint t=2H−1 and the word (B^H A B^{H-1}) with (B=P). The hot short mark at H stays Pascal-visible in every earlier prefix of this block, so one right-end witness settles the whole block. Require (0<A<B), (A\equiv B\pmod4) and (A\equiv1\pmod3). At primes at most H+1 the two runs have at most two residues, and the prime 2 has one. Primes above 2H+1 see fewer offsets than classes.

Let Q be the product of the band primes (H+1<p\le 19H/10), and force (A\equiv-HB\pmod Q). This aligns the run starts at these primes, ensuring admissibility. The remaining candidates are one arithmetic progression of spacing 12Q within (0,B); their number is
```
 L = exp((1/10+o(1)) H),
```
by the prime number theorem in Chebyshev-theta form. The unaligned primes (19H/10<p\le2H+1) have number (m=(1/10+o(1))H/\log H). At each such prime, the progression index is required to avoid exactly (f_p=2H+2-p) residue classes (Gauss's two-interval count). The accepted fraction at this prime is at least 0.94 for sufficiently large H, since (f_p/p\le 1/19+o(1)). The endpoint correction for a varying short-to-long ratio causes no issue: we fix B, vary A, and use the first and second **offset** intervals of respective lengths H+1 and H.

## Truncated CRT is sufficient

Write (r_p=f_p/p) and let k be the largest odd integer at most m/2. For a subset J of at most k unaligned primes, the number of indices landing in the forbidden class set of every (p\in J) differs from
```
 L · product(r_p, p in J)
```
by at most (prod_{p\in J} f_p). This follows by CRT and counting each selected congruence class in an interval. Sum the inclusion–exclusion series only through k; odd truncation is a lower bound for the survivor count. The sum of the counting errors, divided by L, is at most
```
 (k+1) 2^m (3H)^k / L = exp((-1/20+o(1)) H).
```
For the *ideal independent* forbidden probabilities, that lower truncation differs from (prod_p(1-r_p)) by at most the next elementary symmetric sum,
```
 S_(k+1) <= binomial(m,k+1) (0.06)^(k+1)
          <= (e m · 0.06/(k+1))^(k+1).
```
For large H this is at most (0.4^{k+1}), negligible compared with the independent product lower bound (0.94^m). The interval-count error is smaller still. Thus at least (L·0.94^m/2) candidates survive for all sufficiently large H. Any such A works on every prime wheel. Combined with the primorial divisibility lower bound, this proves eventual exactness. It uses neither short-interval prime estimates nor an assumption about actual consecutive-prime realizations.

## Why the archive mechanisms matter

[Gauss's band count](https://github.com/eliottcassidy2000/math/blob/091961848aef3f8af2d85500fdd1b1946d529d2f/research/gauss-gilbreath-exact-primorial-price-through-131071.md) motivates separating hard-aligned from optional wheels, but its single union bound is not needed: the total of forbidden probabilities can grow. [The truncated wheel mean](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md) is the product to approximate; the new estimate proves the needed existence *in a short progression relative to the full wheel period*. [The multi-site CRT test](https://github.com/eliottcassidy2000/math/blob/5a0de6b97d4fd2e031f6a9bb24bce8b57d2a5ba1/research/weil-gilbreath-nineteen-sites-full-crt-68-bit-optimum.md) distinguishes a genuine combined phase from separate local matches. Here we do not need to realize every combined phase: a half-order inclusion–exclusion certificate guarantees at least one inside the allowed interval. No prime-tuples asymptotic is inferred from wheel admissibility.
