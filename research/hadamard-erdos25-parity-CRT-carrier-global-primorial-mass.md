# Sharp unconditioned Haar mass of the parity CRT carrier

Extend [Littlewood's sharp n-prime basis](https://github.com/eliottcassidy2000/math/blob/b9a2d3ec76a3e0d780c759e6026033617627cb22/research/littlewood-erdos25-parity-carrier-sharp-prime-basis-crt.md) from prescribed prime-power witnesses to arbitrary composite moduli, arbitrary measurable equal-mass chart cells and nonuniform witness choices.

For n≥3 suppose E_1,...,E_n are nonempty equal-Haar-mass measurable regions in the profinite integers, and each co-singleton [n]\{i} is realized by one congruence cylinder: it contains all E_j for j≠i and is disjoint from E_i. Let P_n=product of first n primes.

**Theorem.** The common carrier E=union E_i has sharp mass ≤n/P_n. If an additional congruence cylinder of modulus >1 contains all E_i (the all-label parity mark, if modulus 1 is disallowed), then sharp mass ≤n/(2P_n). No restriction to squarefree moduli or preassigned witness prime is required. Both bounds are attainable by actual distinct-modulus parity banks on the same carrier.

## Common baseline plus private residual coordinates

Let the co-singleton moduli be q_i, with exponents e_(i,p). For every prime p any two prescribed residues are compatible at their common precision, because some E_k lies in both cylinders (n≥3). Thus the residue conditions form a nested compatible system at p. Let h_p be their second-largest exponent, increased if needed to the exponent of the optional full-label cylinder. Every E_i satisfies the common p^h_p condition: it satisfies every co-singleton except i and always satisfies the optional full-label rule. Set H=∏ p^h_p.

Beyond h_p at most one co-singleton has a condition, and it belongs to the unique maximizing i. Collect these excess powers into Q_i=∏_{p: e_(i,p)>h_p} p^(e_(i,p)−h_p). Then Q_i are pairwise coprime, and Q_i>1 because E_i must fail its own rule while satisfying the common baseline. In the baseline congruence modulo H, each Q_i coordinate has precisely one marked residue out of Q_i possibilities; this remains a valid CRT decomposition even when p divides H, by writing a baseline point as x0+H y.

Every E_i fixes all residual coordinates Q_j for j≠i, but avoids the single marked choice at Q_i. Thus
    μ(E_i)≤(Q_i−1)/(H ∏ Q_j),
    μ(E)≤ n(min Q_i−1)/(H ∏Q_i).
This decomposition is valid even when different points in the same E_i fail different prime-power factors: they must all fail somewhere in their single private composite coordinate. No choice of representative point is used.

## Integer optimization, exact

Sort pairwise coprime Q_i>1. Each Q_j≥p_j (the j-th prime), since the first j numbers contain j distinct prime factors no larger than Q_j. Put M=Q_1. If M=2 then ∏ Q_i≥P_n. If M=3, Q_2≥4, so ∏ Q_i≥2P_n. If M=4, Q_2≥5 and the ratio ≥20/6>3. If M≥5, ∏ Q_i/P_n≥M²/6>M−1. Thus in ALL cases (M−1)/∏Q_i≤1/P_n. Equality of the numerical bound occurs only for sorted coordinates (2,3,5,...,p_n) or (3,4,5,...,p_n). If a nontrivial cylinder contains the whole carrier, H≥2, giving the sharper bound. There is no advantage from arbitrarily deep prime powers.

For attainment without a common rule use the first n primes, baseline H=1, each E_i the CRT cylinder having one fixed nonzero coordinate at i and zeros elsewhere. Every region has mass 1/P_n; modulus ∏_{i∉T}p_i gives every nonempty subset T. With no modulus-1 rule allowed, choose H=2, keep all labels in the residue 0 mod 2, use at coordinate 2 the nonzero multiple of 2 mod 4 with other regions zero mod 4, and all other prime coordinates as before. The private factors in the baseline parameter y are still the first n primes. For nonempty T take cylinder modulo 2∏_{i∉T}p_i with residue zero, including the full-label cylinder mod 2. Distinct subsets give distinct moduli and no modulus 1. The carrier has mass exactly n/(2P_n).

The conditional parity TV gap remains the preceding finite-model result. This theorem bounds the Haar mass of the carrier, not the TV of the rescaled random response, which is unchanged under an invertible scalar rescaling. It rules out a uniformly positive mass for this particular exact named co-singleton geometry as n grows, not other overlapping aliases, nor an arithmetic delayed escape.

## Three new archive lenses

- [Sharp affine primorial padding](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/gilbreath-reflected-primorial-padding-sharp-three.md) distinguishes prime supports from the additional multiplier needed to align phases. Here a compulsory full-label mark increases the common modulus price by exactly two.
- [Quadratic CRT error prefactors](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/quadratic_crt_primorial_bayes_error_constants_20261211.md) keeps conditional likelihood separate from common-support mass, as needed when comparing the fixed-scale parity gap to its carrier measure.
- [Pollock signed Ferrers half-density classification](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/pollock-zero-target-half-density-ferrers-crt-classification.md) requires a consistent owner on overlapping CRT rectangles. Here a prime has exactly one private owner above the second-largest exponent, and all lower digits are shared.

No arithmetic #25 counterexample or solution is claimed.
