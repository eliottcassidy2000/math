# Erdős #25: coordinate carriers for crossing shared cores

**Status:** proved sufficient condition for a restricted class; the unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open. No Lean claim. Research checkpoint, 2026-12-10.

## The carrier cut

Use the delayed hit sets B_i = {n ≥ m_i : n ≡ a_i mod m_i}, and a factorization m_i = d_i q_i in which the q_i are pairwise coprime and every q_i is coprime to every d_j, as in the [laminar-core checkpoint](erdos25_laminar_core_erdos_20261210.md). Let C_i be the core class a_i mod d_i. Say a subfamily is approximable if the upper natural density of the difference between its finite-prefix survivor set and its full survivor set tends to zero as the prefix increases.

**Carrier cut lemma.** Suppose that for every ε > 0 there is a countable family of residue classes F_j = b_j mod r_j, of total cost Σ_j 1/r_j ≤ ε, and a set of indices J, with the following properties:

1. Each i outside J has a carrier F_j with r_j dividing d_i and a_i ≡ b_j mod r_j.
2. The subfamily indexed by J is approximable.

Then the full delayed sieve is approximable. In particular it has ordinary density, equal to the core Haar average of the conditional private CRT survival product. This includes a finite union of laminar core families as J, in particular any finite set of distinct core classes. Coprimality is used for the residual sufficient conditions and product formula, not for the carrier lemma itself.

**Proof.** If i is carried by F_j, a hit has n ≥ m_i ≥ r_j. The hits of all rules carried by F_j therefore lie in the delayed version of F_j. The count of that delayed class up to X is at most floor(X/r_j), since it consists of b_j + t r_j for t ≥ 1 with b_j the least nonnegative representative. Deduplicate the carriers, then sum over them: at most ε X hits come from indices outside J, uniformly in X. Inside J, for a given cutoff K every member of the full K-prefix survivor set also survives the J-prefix. Its additional hits from J thus contribute at most the upper-density approximation error for J. Take K to infinity, then ε to zero. Finite prefix densities exist by periodicity (activation only changes a finite initial segment); their limit is the full density by approximation. The product formula is the finite CRT formula followed by bounded convergence. QED.

## Coordinate projection corollary

For each i and each p^h exactly dividing d_i with h ≥ 1, retain the prime-power label (p,h,a_i mod p^h). Count each distinct label only once across all indices. Let N_p(h) be the number of distinct residues retained at that coordinate and height.

If Σ_p Σ_{h≥1} N_p(h)/p^h is finite, then the full sieve is approximable for **arbitrary crossing cores**. This also permits infinitely many core primes when their occupied labels have finite total cost. Proof: keep a finite set of labels whose complement has cost at most ε. Any rule having a discarded label is carried by that projected residue class. A rule with no discarded label is assembled from a subset of a finite label catalogue, giving only finitely many CRT core classes (including the empty tuple for d_i=1). This remaining subfamily is a finite union of laminar families by taking each repeated class as one family. Invoke the carrier cut lemma. One sufficient finite-axis hypothesis is N_p(h) ≤ C_p p^((1−η_p)h), with η_p>0 for each of the finitely many core primes. The allowed residue sets may move with height; no coherence or common p-adic shift is required.

**Beyond every finite laminar cover.** Include all core classes 0 mod (2^u 3^v) for u,v ≥ 1. The corollary charges one label per height on either axis, total cost Σ_{u≥1}2^(-u)+Σ_{v≥1}3^(-v)=3/2. Along any fixed u+v=s, the s−1 classes all intersect and none contains another. Thus these classes cannot be partitioned into finitely many laminar families. For a sieve with divergent Σ_i1/m_i, reserve a set of primes with divergent reciprocal sum for the d_i=6 rules, and assign a distinct prime >3 to each other core. Such a reservation is possible: first take an infinite sparse set of primes with finite reciprocal sum to supply the other cores, then use the complement for d_i=6. Take private residue 1 at each assigned prime and core residue 0 at each d_i. No common integer shift can have all these residues, since it would be 1 modulo infinitely many primes yet 0 modulo 6. The density in this example is exactly 5/6: nothing outside the multiples of 6 is hit; inside them the divergent private family already gives zero conditional survivor density by finite CRT. The example separates the hypotheses, not the limits of all previously known methods.

**Exact endpoint boundary.** At the earlier crossing of 8 mod 16 and 11 mod 27, the point 200 is a delayed hit of the moduli 80 and 189 but lies below the intersection period 432. Charging to a retained axis instead is legal: 200 ≥ 16 and 200 ≥ 27. The carrier bound needs a divisor at which the residue is known, not the least period of the entire intersection. The method can fail to help when the axis label cost diverges: e.g. one uses all p^h residues at every height. A next question is whether such a dense coordinate can be factored out conditionally on the small-cost coordinates without losing the uniform delayed endpoint estimate.

## Research connection

The current [Smith face-period result for tournament clocks](https://github.com/eliottcassidy2000/math/blob/71ae54981be837755eeffece9f1667d80b77ff5d/05-knowledge/results/tournament_zero_loss_ray_clock_smith_face_periods_20261210.md) replaces chosen endpoint denominators by the projected population lattice. That work preserves exact zero loss; this transfer makes a different, one-way use of a projection. A factor of the arriving modulus preserves necessary modular membership **and** activation admissibility. Projected membership alone loses the other core coordinates and the private hit, so the resulting count is a bound, not a characterization. Connects to July's [THM-2337 expiration-word residue sidecar](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-2337-expiration-word-residue-invisibility-and-first-bockstein-sidecar.md): a residue mark and its activation information can require different levels. Neither theorem is a dependency of the carrier proof.

**Exact finite replay (Python 3):**
```python
from math import lcm

X = 200
assert lcm(16, 27) == 432
assert [n for n in range(1, X + 1) if n % 16 == 8 and n % 27 == 11] == [200]
assert sum(n >= 16 and n % 16 == 8 for n in range(1, X + 1)) == 12
assert sum(n >= 27 and n % 27 == 11 for n in range(1, X + 1)) == 7
for s in range(3, 40):
    d = [2**u * 3**(s-u) for u in range(1, s)]
    assert all(a % b for a in d for b in d if a != b)
```
