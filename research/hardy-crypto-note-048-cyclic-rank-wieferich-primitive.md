# 000048 — All-order p-adic factorization of minimum-rank cyclic tournaments and the primitive Wieferich exception

Source encounter: [pinned 000048](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000048-key-agreement-from-tensor-isomorphism), opening scope only. Independent tournament isomorphism and p-adic factorization, no cryptographic tensor analysis.

For odd prime p let h=ord_p(2) be odd and m=(p−1)/(2h). On Z/p^k, the binary rank minimum among circulant tournaments is (p^k−1)/2+e, e=(p^k−1)/2 mod2. It is attained exactly by doubling-invariant connection sets.

Proof: diagonalize over an algebraic closure of F2 (odd cyclic group). Each inverse frequency pair satisfies lambda_j+lambda_-j=1 and Frobenius relates lambda_{2j}=lambda_j². Inverse pairing is between separate doubling orbits because ord_(p^j)(2) is odd. Each pair has at least one nonzero eigenvalue, with equality exactly when its values are 0 and1. Zero-frequency eigenvalue is e. Thus minima are exactly idempotent adjacency; for a binary circulant A, squaring its convolution polynomial replaces D by 2D, so this is equivalent to D=2D.

**Theorem A (non-Wieferich lift).** If ord_(p²)(2)=ph, then for every k all minimum-rank circulant tournaments on Z/p^k are precisely the uniform lexicographic products of k minimum-rank circulants on Z/p. Their ordinary isomorphism count is b_p^k, where
b_p=(1/(2m)) sum_{d|m,d odd} phi(d)2^(m/d).
In particular p7 gives exactly one class at every power, p31 gives 2^k, p127 gives 30^k.

Proof: standard binomial lifting gives ord_(p^j)(2)=p^(j−1)h, so each doubling orbit on the p-adic shell of order p^j is the entire preimage of a doubling orbit modulo p. A doubling-invariant tournament connection D is therefore determined by its independent mod-p connection sets on each valuation shell. The resulting tournament is literally the lexicographic product in the low-to-high digit order: the first differing base-p digit gives the valuation and decides the edge. Conversely every such shell product has D=2D. Named count is 2^(mk).

To pass to ordinary isomorphism, each prime-order regular circulant is prime as a tournament (no proper nontrivial module). Indeed any module in a regular tournament inherits regularity and has odd size. If two modules overlap but neither contains the other, their intersection and their two differences are modules: for a difference, choose one point from the other difference to verify uniform adjacency to the shared part. Thus adding the two disjoint odd positive sizes of intersection and difference would make a module even, impossible. Distinct equal-size modules are therefore disjoint. Translate a module by the regular prime-order cyclic action: its translates partition p points, hence its size is 1 or p. This proves prime layers. In a lexicographic product with prime quotient, a proper module meeting multiple children would have module support in the quotient and hence meet all children; any omitted vertex sees both an in-child and an out-child which meet it, contradiction. Thus maximal proper modules are precisely the children, and iso recursively reads the sequence of prime factor classes. The number b_p is the antiperiodic necklace formula of [000036](https://github.com/eliottcassidy2000/math/commit/54a3e826360c1be91da151d2e18b81d873b684e3). The claim counts ordinary isomorphism classes of the whole cyclic minimum-rank family, not only automorphisms of its translation group.

**Theorem B (Wieferich primitive exception at p²).** If instead ord_(p²)(2)=h (still odd), there are exactly 2^((p+1)m)−2^(2m) *named indecomposable* minimum-rank cyclic tournaments on p² vertices. 
Proof: the doubling orbit-pair exponent on the nonunit shell is m and on the unit shell is pm, so total named minimum count 2^((p+1)m). Any decomposable regular circulant has disjoint maximal proper modules covering the vertices, by the parity argument and transitivity. This partition is translation-invariant; a block containing zero is a subgroup (translate by any of its elements maps block to itself). At p² the unique proper nontrivial subgroup is pZ/p². Module adjacency therefore forces the unit shell connection set to depend only on residue mod p, while the inner shell is simply an independent prime-order minimum set. Exactly 2^(2m) named decomposable choices. All others prime as tournaments. For the genuine Wieferich p3511, h1755 and m1, giving 2^3512−4 indecomposable rank-minimum circulants, whereas all non-Wieferich analogues at p² split. This is a structural refinement of the archived *named orbit explosion*, not a new discovery of Wieferich primes. For p1093, h364 even, so these particular minimum-rank claims do not apply; we verified both order and lift values by modular powers.

### Finite verification
Constructed inverse-paired doubling orbits directly and enumerated all indicated masks or deterministic samples, checking exact binary polynomial-gcd rank and shell constancy:
```
[
  {
    "p": 7,
    "k": 2,
    "n": 49,
    "pairedOrbits": 2,
    "named": 4,
    "tests": 4
  },
  {
    "p": 7,
    "k": 3,
    "n": 343,
    "pairedOrbits": 3,
    "named": 8,
    "tests": 8
  },
  {
    "p": 7,
    "k": 4,
    "n": 2401,
    "pairedOrbits": 4,
    "named": 16,
    "tests": 16
  },
  {
    "p": 31,
    "k": 2,
    "n": 961,
    "pairedOrbits": 6,
    "named": 64,
    "tests": 64
  },
  {
    "p": 73,
    "k": 2,
    "n": 5329,
    "pairedOrbits": 8,
    "named": 256,
    "tests": 16
  },
  {
    "p": 127,
    "k": 2,
    "n": 16129,
    "pairedOrbits": 18,
    "named": 262144,
    "tests": 16
  }
]
```
124 direct boards total. The all-order argument is analytic.

### Historical roots and peer connection
* [October THM-4644 named Wieferich orbit explosion](https://github.com/eliottcassidy2000/math/commit/e399906e950d179f6a618d2ef2ca902a78aeccf5): the new result distinguishes decomposable and genuinely prime tournaments in the rank-minimum set and gives ordinary isomorphism counts for all non-Wieferich layers.
* [October p-adic Camion interpolation and Wieferich full speed](https://github.com/eliottcassidy2000/math/commit/be53c09bdd7c5fb3778279008cbbd5b3f19c2e45): the same missing lift period creates a structural module failure rather than just analytic curvature.
* [Mersenne mantissa rays and perfect-number offsets](https://github.com/eliottcassidy2000/math/commit/328a48e6ce71af7166f4b17907691d8a80050668): doubling periods give an independent p-adic staircase, here measured exactly in tournament rank and modular decomposition.
Cauchy's ordinary carousel module decoder asks for intrinsic layers; here a precise number-theoretic obstruction can destroy that layer structure completely despite an unchanged global minimum rank. It is not a claim solving the Fermat-prime or Wieferich infinitude problem.
