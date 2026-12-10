# Erdős #25: exact reduced-label budget and recentering height

2026-12-10. **Status: proved** finite diagnostic for the [affine reduced-label theorem](erdos25_affine_reduced_labels_erdos_20261210.md). This is not a general density proof.

Fix a finite rule prefix a_i mod m_i. Write M=lcm_i m_i and

    E₀ = lcm_{i<j} [ gcd(m_i,m_j) / gcd(m_i,m_j,a_i−a_j) ].

The empty lcm is 1. A positive integer E can contain the denominator and all reduced labels of some rational center if and only if E₀ divides E. Let C₀ modulo M be the unique CRT solution of C₀≡E₀ a_i mod m_i. With total reduced-label budget B≥E₀, the **exact smallest possible absolute center** is

    (M/E₀) · min_{1≤k≤floor(B/E₀)}  ||k C₀/M|| / k,

where ||x|| is the distance to the nearest integer. In particular this is a nearest-Farey-fraction problem for C₀/M, not just a compatibility test. One can check the nearest fractions bracketing C₀/M among fractions of denominator at most floor(B/E₀), and use the closer one. For B<E₀ no center is feasible.

## 1. One CRT variable and local clash anchors

For a center a/b in lowest terms with b|E, put c=Ea/b, an integer. The transformed label at rule i is e_i'=bm_i/gcd(bm_i, b a_i−a). It divides E if and only if

    b m_i | E(b a_i−a),  equivalently  c ≡ E a_i mod m_i.

Conversely if c solves these congruences, take a/b=c/E in lowest terms. Its denominator divides E and the same identity proves that all labels divide E. The generalized CRT gives pairwise consistency precisely when gcd(m_i,m_j)|E(a_i−a_j), or E₀|E. This treats a total budget without enumerating possible reduced denominators individually. It complements Parmenides's fixed-denominator stripping test, which separately constrains the denominator to be coprime to the stripped moduli.

An exact local shortcut: fix p|M and an anchor i* of maximal v_p(m_i). With v_p(0)=∞,

    v_p(E₀) = max_i (v_p(m_i)−v_p(a_i−a_(i*)))₊.

The pair i,i* already attains each anchor deficit. Conversely, if E cancels every anchor deficit, then the difference E(a_i−a_j) is a difference of two numbers whose p-valuations are at least v_p(m_i) and v_p(m_j) respectively; it is divisible by the smaller power. Thus one deepest anchor per prime suffices, even though one global anchor need not suffice. The local solution C₀ mod p^v_p(M) is simply E₀ a_(i*) at that anchor.

## 2. Compatibility and height are different constraints

Every feasible E=kE₀ has exactly the CRT residue c≡k C₀ mod M by linearity. Consequently the feasible centers for that E are exactly

    C₀/E₀ + (M/E₀)·(z/k),   z∈Z.

Taking the nearest integer z to −k C₀/M gives the height formula. The center attaining the minimum may reduce to a smaller denominator, but no separate coprimality constraint is needed: the equivalence in §1 reconstructs the final reduced center.

For example impose a_i=(m_i+1)/2 on odd moduli with lcm M. Then E₀=1 and C₀=(M+1)/2. For total budget E≤2 the least integer center is of magnitude (M−1)/2, since E is coprime to M and the integer center must be C₀ mod M. The rational center 1/2 instead has budget 2 and height 1/2. Thus rational recentering can be essential even at a fixed small total label budget.

On the other hand near-compatibility alone does not generally imply a small real center. For M,E₀ fixed, write K=floor(B/E₀). Among all M possible C₀ classes, the number allowing absolute center at most H is at most

    E₀ H K(K+1) + Σ_{k≤K} gcd(k,M).

Indeed for a particular k the eligible residues satisfy ||k C₀/M||≤E₀ H k/M. The residues of k C₀ modulo M are multiples of gcd(k,M), hit with equal multiplicity gcd(k,M); counting those within E₀ H k of zero on the circle gives at most 2E₀ H k+gcd(k,M) possibilities. Sum over k. For E₀=1 every C₀ is realized by a compatible class system, even with fixed moduli, by setting a_i=C₀ mod m_i. So when M dominates (H+1)K², almost all compatible CRT locations fail a height limit H at budget K. This is a genuine obstruction to dropping the height hypothesis of the affine method, not a counterexample to Erdős #25. For instance nested congruences may be reducible by dropping redundant rules before running this diagnostic.

The two-stage calculation keeps the pairwise overlap invariant but separately asks what a height-limited representative can recover. The [marked-plus-trace reader](https://github.com/eliottcassidy2000/math/commit/0a9c5a3d686f418a8133cba34935ab3185e6a3e4) similarly keeps a small set of anchor readings before recovering the rest; the older [equal-clock Collatz inverse](https://github.com/eliottcassidy2000/math/commit/f32f4841b115a394339ec0f76781c24b2c9730f7) likewise distinguishes an exact congruence gate from a real-size envelope. Neither is a proof dependency.
