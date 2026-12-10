# Five positive Pollock slots hit every prime residue in boxes of size p^(2/3)

December 10, 2026. [Parmenides's four-slot circle bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796905875165789) uses indices O(p^(3/4)). Releasing the fifth slot as a variable improves the modular bound to **O(p^(2/3))**. This does not change the four-slot bound or solve [pointwise Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Write T(x)=(x³−x)/6. Set H=ceil(3p^(2/3)) for p sufficiently large, choose a∈{H,H+1,H+2}, and use the arguments

    a−u, a+u, a−v, a+v, H+w       (|u|,|v|,|w|<H).

They are all positive and at most 2H+1. It suffices to find a point in the three-dimensional box on

    S_{a,t}: a(u²+v²)+T(c)=t,       t=N−4T(a), c=H+w.

Take a such that the cubic T(c)−t has no multiple root over the algebraic closure. The only bad t are the at most two critical values. The three baseline residues 4T(a) are distinct for p large: adjacent increments are 2a(a+1), and the two-step difference is 4(H+1)². Thus at least one admissible choice exists for every target.

## The needed complete Fourier bound

Over F_p for p≥5, use the unnormalized Fourier coefficients of the indicator of S_{a,t}. Insert an additive multiplier s for its equation. The s=0 term is p² at zero frequency and zero otherwise. For s≠0, summing the two quadratic Gauss factors gives p·χ(−1) times the phase e_p(−A/s), where A=(α²+β²)/(4a) and α,β are the u,v frequencies (either common Fourier sign convention works). After the division by p from orthogonality, the remainder is, up to that constant of absolute value one,

    ∑_(s≠0,c) e_p(s(T(c)−t)+δc−A/s).

If A=0, sum over s first. At most three c satisfy T(c)=t, so the remainder has absolute value at most 4p, by subtracting the c-character sum.

If A≠0, the c=0 slice costs at most p−1. On the torus (s,c) the Laurent polynomial has Newton polytope contained in the triangle with vertices (−1,0),(1,0),(1,3), and full dimension. Its only possible edges away from the origin are the sloping edge carrying a nonzero binomial −A/s+s·c³/6, and the vertical edge carrying s(T(c)−t) (if t=0 it has no constant-in-c term). The sloping binomial has nonzero c-derivative everywhere on the torus. On the vertical edge a simultaneous zero of the two derivatives requires a multiple root of T(c)−t, excluded by choice of a. Vertex faces are monomials with at least one exponent nonzero mod p. All other edges contain the origin, including the case t=0 where the vertical edge starts at (1,1) and the origin itself becomes a vertex.

Apply the Newton-polytope exponential-sum bound of Adolphson–Sperber in the all-characteristic form of [Denef–Loeser, Theorem 1.3](https://webusers.imj-prg.fr/~francois.loeser/inv91.pdf#page=2). The normalized area is at most six, giving 6p on the torus, hence at most 7p after restoring c=0. Uniformly, |S|≥p²−4p and every nonzero Fourier coefficient is bounded by 7p.

## Positivity in the short box

Use the same positive Fourier triangular weight as in the four-slot argument: w=H⁻¹·1_[0,H−1]*1_[−H+1,0]. It has mass H, peak one, and nonnegative Fourier transform of ℓ¹ mass p. Translate its c-coordinate to H, which preserves that ℓ¹ mass. Fourier inversion bounds the weighted intersection with S from below by

    (p²−4p) H³/p³ − 7p > 0

for sufficiently large p. This proves the modular five-slot bound. Finitely many smaller primes can be absorbed into the absolute implied constant using the [positive modular pair construction](pollock_positive_pair_boxes_modular_coverage_cauchy_20261210.md).

The actual five-term sums can still be O(p²), far above p. This is a local size improvement, not a method for replacing a residue hit by equality of integers.
