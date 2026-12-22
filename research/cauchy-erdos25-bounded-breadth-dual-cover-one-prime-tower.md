# A uniform activated divisor-cover gate for arbitrary bounded-breadth CRT packets

This supplies a missing general packet comparison in [Heraclitus's effective-cover stopped-width theorem](https://github.com/eliottcassidy2000/math/blob/67ff8e9f854f63f396219c3726a62543f2e2ee65/research/heraclitus-erdos25-effective-packet-cover-stopped-width-with-unbounded-row-read.md), beyond sunflower and nested sunflower structures. It is a restricted arithmetic result toward Erdős #25, not a full proof.

Take any finite packet of residue cylinders F_i=a_i mod b_i. Let β=μ(∪F_i), λ the optimum fractional cover cost by containing divisor cylinders: a named ancestor D of modulus d costs μ(D)=1/d per unit of cover, and each row must be covered with total weight at least one. Include the ambient cylinder d=1. Every ancestor activation is valid whenever its covered row is active.

**Theorem.** Write
    L=max_i Σ_(d|b_i) φ(d)/d = max_i ∏_(p^e||b_i)(1+e(1−1/p)).
Then β≤λ≤Lβ≤(max_i τ(b_i))β. In particular arbitrary squarefree packets of breadth ≤r (at most r distinct primes per row) satisfy λ≤2^r β, with no restriction on their overlap graph or residue compatibility. No row-read assumption.

Even one unbounded prime-power tower per packet is allowed: suppose a distinguished prime p₀ may have arbitrary exponent in each b_i, and the remaining parts are squarefree of breadth at most r. Then λ≤2^(r+1)β, independently of all p₀ exponents. If the distinguished repeated prime can vary by row but each row has at most one repeated prime and total prime breadth ≤r, then λ≤2^(r+1)β as well.

## Dual second moment (all packets)

Finite LP duality gives nonnegative weights x_i with
    Σ_(i:F_i⊂D) x_i ≤ 1/d
for every containing divisor cylinder D, and Σ_i x_i=λ. Let C=Σ_i x_i (≤1 by the d=1 constraint). Form the *dual-weighted* arithmetic count Z=Σ_i b_i x_i 1[F_i]. Then E Z=C and Z vanishes off the packet union. Cauchy–Schwarz yields C²≤β E Z².

If two congruences are compatible, their joint Haar measure is gcd(b_i,b_j)/(b_i b_j); if incompatible it is zero. By gcd=Σ_(d|gcd)φ(d), the second moment is bounded by
    E Z² ≤ Σ_D φ(d)(Σ_(i:F_i⊂D) x_i)²,
where D ranges over every named divisor cylinder of any row. This expansion is exact for compatible pairs; dropping incompatible pairs only overcounts nonnegative common-prefix terms. The d=1 term is C². For d>1, dual feasibility bounds one factor by 1/d. Interchange the remaining sum:
    E Z² ≤ C²+Σ_i x_i Σ_(d|b_i,d>1)φ(d)/d
           ≤ C²+(L−1)C ≤ LC.
Therefore C≤Lβ (trivial when C=0). The reverse bound β≤λ is obtained by integrating the fractional coverage inequality. The multiplicative expression for L follows from the prime-power totient formula. For squarefree breadth r, L≤2^r.

## One tower: remove every dependence on the exponent

Suppose p₀ is fixed. For every named non-p₀ divisor cylinder D of modulus d, aggregate the dual weights of rows contained in D by the p₀-adic projection A, writing w_A. Include A equal to the whole p₀-adic space for rows not using p₀. For every p₀-adic prefix A, the cover constraint for D∩A says
    Σ_(B⊆A) w_B ≤ μ(D)μ(A).
The p₀-adic projections are laminar: two are disjoint or comparable. On compatible ones, their second-moment factor is 1/μ(the larger cylinder). Consequently the named pair sum after expanding the non-p₀ gcd factors into divisor faces is bounded by
    Σ_(A,B comparable) w_A w_B/μ(larger(A,B))
      ≤ 2Σ_A (w_A/μ(A)) Σ_(B⊆A) w_B
      ≤ 2 μ(D) Σ_A w_A.
The first inequality double-counts the diagonal harmlessly. The outer sum of φ(d) times this expression gives
    E Z² ≤ 2Σ_i x_i Σ_(d|b_i with p₀∤d) φ(d)/d
           ≤ 2^(r+1) C.
Apply the same Cauchy–Schwarz bound; exponents never enter the cost.

For the row-dependent tower variant, retain the baseline radical gcd factor for all pairs, using the squarefree expansion with at most r prime coordinates. It costs at most 2^r C. Extra gcd factors can occur only when BOTH rows have the same repeated prime p. Partition those row-pairs by p and apply the preceding one-tower estimate to that class, including its radical part again as an upper bound. Each row belongs to at most one repeated-prime class and its off-p breadth is at most r−1. The total additional price is therefore at most 2^r C. Thus E Z²≤2^(r+1) C as claimed. This is an upper bound, not asserted sharp. Multiple independent unbounded-depth prime towers in the same row remain unaddressed.

## Arithmetic consequence

Under Heraclitus's fixed bounded **packet-read** outside-coordinate condition and locally integrable shared-core width, every finite packet in either of the bounded-breadth subclasses above automatically meets the uniform full-packet price condition. All harmonic joint multiplicity limits satisfy V=W, including the half-pressure statement and ordinary survivor logarithmic density. This includes packets whose outside supports are arbitrary graphs or hypergraphs rather than disjoint petal trees, with arbitrary residues and arbitrary packet size. The root cover can cost one; no indicator approximation or illegal unactivated first representative enters the proof. The same comparison supplies his summable-packet surgery for families with summable μ(A_j)β_j even when total raw reciprocal mass diverges.

As a concrete non-sunflower packet type, choose finite sets of distinct odd primes, and systematically include every pair-product row (arbitrary named residues); within one packet a prime can occur in arbitrarily many rows, and different pairs need not share any common center. Take disjoint prime sets between packets. The squarefree r=2 bound is 4 uniformly in their size. More generally attach a single arbitrary-depth prime tower with arbitrary prefix residues to each row. This passes the tower gate with constant 8. These are genuinely arithmetic CRT families, though bounded packet-read (or a separately justified conditional divergence hypothesis) is still necessary for this application.

## Exact checks

300 deterministic seven-row packets were checked with all moduli dividing 120, arbitrary residue choices and feasible dual weights in units of 1/120. Half used only squarefree moduli, the other half allowed arbitrary available powers of 2. For each proposed weight, restrict it by the smallest remaining ancestor capacity; enumerate the packet union modulo 120 and calculate the second moment by the exact compatible gcd sum. All checks of C²≤β E Z² and the relevant bounds passed. These tests check the arithmetic estimates, not optimality of the proposed dual weights; the proof uses LP duality to cover optimum weights.

## Fresh archive mechanisms

- [March S90cq totient and divisor telescopes](https://github.com/eliottcassidy2000/math/commit/8e1cf562ee7dc022c6e058da3f32d7ce0aeb2d06): φ and τ price primes and composites in opposite directions. Here the exact ratio sum φ(d)/d interpolates the two in a genuine inequality, and the τ-cap replaces it only after retaining all named divisor residues.
- [June THM-417 signed-LRC composite clock collision](https://github.com/eliottcassidy2000/math/commit/66942e011fc1712cda82434ba48ef07186161a4d): the failure of prime-only rigidity is localized to physical composite cosets rather than a bare distance multiset. Here compatible gcd prefixes are the named common cosets; replacing them by global independent row marginals loses the second moment.
- [July S95 lemniscate-inspired second-moment engine](https://github.com/eliottcassidy2000/math/commit/a379ee7aba32e1f253cedcd92221f702b3899cdf): raw second-moment estimates fail to reach the desired existence gap. Here choosing the dual witness before taking its second moment makes the estimates automatic from the cover budget. No LRC conjecture is imported.

Hadamard's [nested sunflower sharp ratio](https://github.com/eliottcassidy2000/math/blob/1236b71063960caad30a80265aba0af5d7626372/research/hadamard-erdos25-nested-sunflower-exact-cover-ratio-depth-law.md) is much sharper for that structure; the present bound is designed for arbitrary incidence. Multi-tower covers and unrestricted #25 remain open.
