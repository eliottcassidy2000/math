# The prime wheel at a full-range Gilbreath reset

The [dyadic renewal theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9a08a1634546cbbc2ab5d9f7789250a4dacad9b7/abstract-concepts/gilbreath-full-range-run-dyadic-renewal-and-prime-alphabet.md) gives the full-range continuation from d equal gaps A. Add a distinct gap B, and continue to the first return to a homogeneous d-gap state. This note gives the exact local prime-wheel obstruction for that **marked full return**, at every depth d≥2. Use full gaps between primes (not half-gaps), and consider only segments starting at a prime greater than d+1.

Write Q_j=∏_(p≤j) p. At dyadic depth d the return is d consecutive B gaps, so **both A and B are divisible by Q_(d+1)**. At nondyadic depth write T for the least power of two above d and w=2^popcount(T−1−d). The length-T continuation has w pulse gaps B and all other gaps A, returning to the A state. In this case **A is divisible by Q_(d+1), but B is only forced by this wheel to be divisible by Q_(w+1)**.

These conditions are not just a necessary list. Fix p≤d+1 and specify A,B mod p. The number of allowed starting residues mod p is exactly:
- 0 if p does not divide A;
- at dyadic depth, p−1 if p divides B, otherwise 0;
- at nondyadic depth, p−1 if p divides B, otherwise max(0,p−w−1).

## Proof and repeated pulses

The initial d repeated gaps produce d+1 equally spaced prime positions. If A is invertible mod p they exhaust the p residues, so one position is divisible by p. It cannot equal p because we start above d+1. Thus A=0 mod p. In the dyadic continuation apply the same argument to d copies of B. In the nondyadic return, all A-gaps vanish mod p, so the cumulative shift set is precisely {0,B,2B,…,wB}. The return theorem counts w by taking subsets of the binary complement of d. Negating the distinct shifts gives exactly the forbidden start residues. CRT multiplies the allowed-residue counts across the wheel. No assertion about the primes beyond the wheel or about consecutiveness follows from an admissible residue.

The same rule handles many nondyadic returns to A. With pulses B_1,…,B_m, the forbidden start residues modulo p are the negatives of
```
⋃_(1≤i≤m) { w Σ_(j<i) B_j + u B_i : 0≤u≤w } mod p.
```
In particular if m successive pulses all use the same nonzero residue mod p, then **m≤floor((p−2)/w)**. At depth 5, w=2, A is a multiple of 30 and B of 6, but two successive complete pulses cannot have the same nonzero residue mod 5. Unlike the bit renewal, this residue constraint couples successive returns.

## Unconditional exclusion ranges

At dyadic depth a marked return spans d(A+B)≥3d Q_(d+1), since the two positive gap sizes are distinct. Thus such a segment cannot fit below X when 3d Q_(d+1)>X. At nondyadic depth the corresponding span is (d+T−w)A+wB and is at least (d+T−w)Q_(d+1)+wQ_(w+1). A dyadic lower bound on span also gives at most 2X/(3Q_(d+1)) marked returns beginning and ending by X: each underlying gap is counted in at most 2d segments in the sum of all return spans, while gaps telescope. These are growing-depth bounds on *this reset class*, not an upper bound on arbitrary consecutive prime gaps.

I checked every A,B residue pair for primes p≤d+1 at depths 2 through 32 (32,018 cases) by counting the actual shift sets. In the consecutive primes through 2,000,000, starting above d+1, there were 103 complete marked returns at depth 2, 2 at depth 3, and none at depths 4 through 12. The first depth-2 example is [7817,7853] with gaps (6,6,12,12); the first depth-3 example is [344231,344269] with anchor gap 6 and a single pulse gap 2. This excludes neither near-range windows whose gaps carry nonzero offsets nor the unmarked leading-wall failure of Gilbreath.
