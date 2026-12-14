# Sharp one-pulse constant for three odd shifts

Let (a,b,c) be positive odd integers with gcd 1, with distinct subset sums, and let (B(z)=(1+z^a)(1+z^b)(1+z^c)). Write (P=abc). For odd demand (m), restrict to nonnegative integral periodic covers whose slack (B(E)x-m) has exactly one nonzero site in the specified period, of size one. The largest admissible period is

```
N_{max}(m)=√(2Pm)+O_B(1).
```

Consequently the best density excess in this class is (1/(8√(2Pm))+O_B(m^{-1})). For the eight-point stencil with shifts 1, 3, 9 this is (1/(8√(54m))+O(m^{-1})). In particular it gives that upper bound without restricting the class, but the matching lower constant is only proved in the one-pulse class. This is a raw multicover calculation, not an inference about primes.

This sharpens the quantitative construction in [Hadamard's drift law](https://github.com/eliottcassidy2000/math/commit/47861716bd8ec1241cf6908d3905bfeb526c7ead) on a designated seam class. It differs from [Euclid's even-period quadratic spline](https://github.com/eliottcassidy2000/math/commit/7146b807460230673a477e0763525f3d874ebbcf).

## Circulant criterion

Translate the pulse to site 0. Even (N) is impossible: pairing the cover equation with the alternating character annihilates the left-hand side and uniform demand but not the unit pulse. For odd (N), all zeros of (B) have even order, so the unique rational candidate is (x=m/8+K_N), where (K_N=B(E)^{-1}\delta_0). Summing the equation forces (mN+1=0 modulo 8). If also (gcd(N,P)=1), each shift (E^a,E^b,E^c) is a single odd cycle, and each factor (1+E^a,1+E^b,1+E^c) has determinant 2. The image thus has index 8 and is exactly the lattice of integer vectors whose sum is divisible by 8. The sum congruence suffices for integrality in these periods.

## Green function and sharp constant

The common root of all three factors is only (-1) (use gcd 1), and dividing by ((1+z)^3) gives value (P) there. Thus

```
1/B(z)=P^{-1}(1+z)^{-3}+R(z),
```

where every pole of (R) has multiplicity at most two and is at a fixed root of unity of even order. Uniformly for odd (N), each such pole stays at distance at least a constant times (1/N) from the Fourier grid, and the number of grid points in each successive distance band of width (1/N) is bounded. The normalized sum of absolute values of the sampled partial fractions of degree two is (O_B(N)\sum_{k\ge1}1/k^2); degree one costs (O_B(\log(N+1))). Inversion therefore changes the principal kernel by (O_B(N)) at every site, with no coprimality requirement for this bound.

For (J_N=(1+E)^{-3}\delta_0), let (g_i=(-1)^iJ_N(i)) and extend antiperiodically. On (1 ≤  i ≤  N), writing (h=i-1), one gets

```
g_i=-N/8+hN/4-h(h-1)/4.
```

Indeed the conjugated first inverse is constant (-1/2) on these indices. Each of the next two inversions integrates the negative of the preceding row by forward differences and fixes its integration constant by (g_{N+1}=-g_1). The positive quadratic envelope has peak (N^2/16+O(N)), achieved to that precision at an odd index near the midpoint. Hence

```
\min_i K_N(i)=-N^2/(16P)+O_B(N).
```

Necessity of (N ≤ √(2Pm)+O_B(1)) follows from nonnegative (x). Conversely for odd (m), take (N\equiv-m^{-1}\pmod 8) and (N\equiv1\pmod{P}), with (N) the largest such integer below (√(2Pm)-C_B). This is within bounded distance of the threshold and produces nonnegative integral marks. Summing the equation gives excess (1/(8N)), as claimed.

## Archive transfers and check

* [Marked tensor network](marked-tensor-network-precision-and-character-support.md): keep the leading character contribution separate from the cheaper spectral channels.
* [Tangent topology quartet count](../05-knowledge/results/tangent-topology-lifts-quartet-congruence-and-first-collision.md): separate the first shape-sensitive term from all lower-order corrections; here the quantity being optimized is the minimum of an inverse kernel instead.
* [A203069 fourth-order cluster expansion](../05-knowledge/results/a203069-fourth-order-prime-query-blind-spots.md): isolate a defect and retain its full signed response rather than only recording its support. No assertion about additivity of multiple pulses in the optimization follows.

As a direct check, for shifts (1,3,9), I evaluated the three odd-cycle inverses for all 400 odd (5 ≤  N ≤ 1201) coprime to 3, verified the defining impulse equation, and checked integrality and nonnegativity at the first demand in the permitted residue class above (-8\min K_N).