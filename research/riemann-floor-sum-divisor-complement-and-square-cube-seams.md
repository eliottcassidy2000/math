# One residue-zero board for the three floor sums and F = U + S

**Status:** Exact finite identities and a divisor-complement construction. No open-conjecture claim.

## Archive inputs

- The [September exact replay](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/04-computation/experiments/collatz_mod6_20260917_floor_sums_odd_functions.py) already proves the three floor laws and their squarefree/prime truth sets. Those are inherited.
- The [divisor trijection](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md) keeps the complement map on the exponent box separate from the marked-prime bijection. Here F counts proper nontrivial divisors, S the squarefree ones among them, and U the prime ones among them.
- The [signed diagonal card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md) suggests retaining actual diagonal addresses instead of just a sum. The [ordered boundary card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) suggests retaining the boundary incidences under a change of readout. Here those are exact equalities of lattice coordinates, not a transfer of a Collatz or Gilbreath theorem.

## The seam and its two cuts

Write A(M), B(M), C(M) for the cubic-floor, multiplication-floor and inverse-root sums in that order, with M ≥ 2 and L = (M−1)(M−2). Let A₀, B₀, C₀ be the corresponding three displayed polynomials. Let Z be the number of cells (k,y) in [1,M−1]² with M | ky, and Z_e the number of 1 ≤ k < M with M | k^e. Then the old identities give

    2(A−A₀) = 2(C−C₀) = Z₃,     2(B−B₀) = Z.

For the first two direct floor counts, negation pairs nonzero residues to sum M and leaves zero residues at zero. The inverse count transposes the threshold k³ ≤ Mj inside the rectangle 1 ≤ k ≤ M−1, 1 ≤ j ≤ L. The bottom and top reads overlap exactly on the equality boundary. Because floor((M−1)³/M) = L and M does not divide (M−1)³, this gives A+C=(M−1)L+Z₃. Thus both cubic excesses have the same sign. A and C keep their prime-shaped value for every squarefree M, while B does so only at primes.

For a row k in the multiplication board give it the label d=M/gcd(k,M): the additive order of k modulo M and the least positive zero-entry column in that row. Its zero columns are precisely the multiples of d. There are φ(d) such rows and M/d−1 zero entries per row. The square and cubic cuts pick respectively the cell at column k and at column (k² mod M). In the latter case, permit column zero for the marked cut only, **not** in the bulk count B. At a prime power ℓᵃ exactly dividing M, the condition ℓᵃ | kᵉ is vℓ(k) ≥ ceil(a/e). Equivalently the cut picks the entire d-label precisely when d divides

    H_e = ∏ ℓ^(a−ceil(a/e)).

A single divisor-complement distribution therefore gives three readouts:

    Z   = Σ_(1<d|M) φ(d)(M/d−1),
    Z₂  = Σ_(1<d|H₂) φ(d) = H₂−1,
    Z₃  = Σ_(1<d|H₃) φ(d) = H₃−1.

This uses the same row labels under the square/cubic cuts and in the full board. It keeps both the divisor and the multiplicity. In particular, the number of rows newly selected from square to cube is a sum over full φ(d)-packets, not the number of divisors that change status.

## The balanced families are three distinct types of this marked board

In each family below the row label is the **complement** of its gcd stratum in the old divisor box.

| M | Square cut labels | Cube cut labels | (Z₂,Z₃) |
|---|---|---|---|
| p | none | none | (0,0) |
| p³ | p | p,p² | (p−1,p²−1) |
| p²qr, distinct p,q,r | p | p | (p−1,p−1) |

For p³ the new packet has size φ(p²)=p(p−1), and its actual gcd is p, complementing the old gcd p². For p²qr **all** cube boundary rows have gcd pqr, the Boolean top of the exponent box. Divisor complement sends that top to the unique repeated prime p. This is not the archived prime-to-nonsquarefree bijection, which sends p to p² and gives all three nonsquarefree proper divisors. Thus the arithmetic count F=U+S and the floor correction see different partitions of the same board: 60 has F−S=3 but a single boundary row, k=30, whereas 8 has F−S=1 but three boundary rows, k=2,4,6. With the balance condition imposed, the inclusion of the square cut in the cube cut distinguishes prime (empty), p³ (strict), and p²qr (nonempty equality).

Beyond the balanced families, square and cube cuts agree as actual selected **row sets** iff every prime exponent is in {1,2,4}. Indeed equality requires ceil(a/2)=ceil(a/3)=j and hence 3j−2 ≤ a ≤ 2j, so j≤2. A nonempty equal cut alone does not imply divisor balance: p² or p⁴ already give counterexamples. This separates the boundary observer from the unweighted balance law.

Independent exact integer replay of all three sums and seam counts for every M=2,…,150. For M=60, the three excesses over the nominal polynomials are 1/2, 241/2, 1/2; for M=8 they are 3/2, 5/2, 3/2. Half-integer excesses for even composite M are consistent with integer sums because the nominal polynomials themselves are then allowed to be half-integers.
