# Exact peak-sized Fourier bank at every scaled octahedral rung

2026-12-22. Project 01 directional-series subproblem. Extends [Heraclitus's octahedral Fourier quotient](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7b6e9e8ffc45fd964f3654749210ac3e61ad557d/research/heraclitus-project01-four-coordinate-octahedral-fourier-phase-order-barrier.md) and [Hardy's balanced integer lattice](https://github.com/eliottcassidy2000/math/blob/009e2e4f6d5c616bb3cd9538723c57b63ee801da/research/hardy-absolute-shtuka-balanced-integer-octahedral-direction-lattice.md). We resolve the subbank question on c=3h−1, over EVERY field containing a primitive (19h)-th root. This is not a global shtuka construction.

## Theorem

Let h≥1, c=3h−1. On the normalized exponents (x,y,z) of each homogeneous layer of the four-variable box [0,c]^4, there is one common bank of exactly M=18h³+h characters, all of order dividing 19h, injective simultaneously on every layer. It attains the dimension lower bound. Unlike the full group bank of 19h³ characters, no h³−h redundant reads are needed.

Let ζ have order 19h, η=ζ^19, χ(x,y,z)=ζ^(x+3y+8z), and ψ_(a,b,d)(x,y,z)=η^(ax+by+dz). All characters factor through G=Z³/hΛ where Λ is the kernel of x+3y+8z modulo 19. The seed quotient separates each homogeneous cap-2 layer (check the nonzero differences with max(|x|,|y|,|z|,|x+y+z|)≤2; none maps to zero). Characters χ^v ψ_r are distinct for 0≤v<19, r∈[0,h−1]^3 by restriction to hZ³ then to the quotient by hZ³.

Use all h³ values of r for v=0,...,15. For each of v=16,17,18, use only the following fixed staircase B_h: for k=1,...,h and j=1,...,min(h,2h−2k+1), put
  L_h(k,j)=max(0, min(h−1,2h−k−j)−max(0,−h−1+k+j)+1).
Include (k−1,j−1,l−1) for 1≤l≤L_h(k,j).
Then |B_h|=(2h³+h)/3 and the overall count is 16h³+3|B_h|=M.

## Proof of the residue staircase

For the layer of four residue digits with sum s, projection onto the first three digits is
 R_s={(a,b,d)∈[0,h−1]^3: s−h+1≤a+b+d≤s}.
The character bank B_h separates every such R_s simultaneously.

Here is a general nested recovery operation. Group unknown coefficients by the remaining coordinates, with first-coordinate values all distinct within each fiber. At moment k−1 in the first coordinate, subtract already recovered fibers of size <k. The remaining unresolved moment function is supported exactly on the tails with fiber size ≥k. Recover this function using a separate bank on those tails; each fiber of size exactly k now has k Vandermonde equations with distinct nodes and hence is recovered. Iterate ascending k. No generic determinant or characteristic-specific choice is used.

For R_s, after step k the active pairs (b,d) satisfy
 s−2h+1+k ≤ b+d ≤ s−k+1.
Applying the same nested recovery to b with threshold j, the active third digits satisfy
 s−3h+1+k+j ≤ d ≤ s−k−j+2, 0≤d≤h−1,
provided j≤min(h,2h−2k+1), otherwise empty. This interval contains at most L_h(k,j) digits: its untruncated length is constant in s, and its center aligns with (h−1)/2 at s=2h−2. The corresponding first L_h(k,j) characters of the cyclic h-table are Vandermonde on these distinct digits. This proves the common bank works. The sum of all L_h(k,j) is the cardinal of R_(2h−2) by counting fibers twice, namely the peak of (1+z+...+z^(h−1))^4, (2h³+h)/3. The formula also works when h=1.

## Lift into the scaled octahedral bank

For a fixed original degree D write each of the four coordinates as a residue digit in [0,h−1] plus h times a digit in {0,1,2}. Group first by the three projected residues r; the fourth residue is forced by D. The quotient digit sum is t=(D−sum of four residue digits)/h. The group has size the t-th coefficient of (1+u+u²)^4:
  1,4,10,16,19,16,10,4,1
(outside 0,...,8 it is empty). On a fixed residue group, χ separates the distinct quotient triples via the seed lattice. Read moment v=0 through 15 across all quotient characters ψ_r, inverting the full h³ Fourier matrix at each moment. This recovers every residue group's first 16 moments and therefore fully solves all groups of size at most 16.

The remaining size-19 groups have t=4. Their residue support is exactly R_(D−4h) (empty if impossible). Subtract contributions of the solved groups at each new read; for v=16,17,18, use the staircase B_h and the theorem just proved to recover the three missing moments on that support. Each remaining group now has all 19 moments and distinct nodes, so Vandermonde finishes. This is a constructive proof, valid in any splitting field: Fourier inversion divides only by h, and roots are distinct by assumption. No need for primitive root of order 19h³. The central layer has dimension M, so fewer lines cannot be universal.

## Exact finite replay

Independent modular Gaussian elimination of EVERY degree using the literal selected characters (no block elimination assumption):
- h=1, F_191, ζ=69: 19 reads, all 9 degrees, maximum rank 19.
- h=2, F_191, ζ=38: 146 reads, all 21 degrees, maximum rank 146.
- h=3, F_229, ζ=81: 489 reads, all 33 degrees, maximum rank 489.
Checked staircase cardinality and all threshold interval caps for every h=1,...,25. The algebra above is the all-h proof.

## Archive mechanisms, rather than shared numerical names

- [July THM-2033 tournament sign-sum / Vandermonde](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae): the decisive invariant is distinct named nodes. Here one keeps the residue name so repeated projected nodes do not incorrectly enter an ordinary Vandermonde.
- [August short Graver prefix-order Fourier bank](https://github.com/eliottcassidy2000/math/commit/d1b894297cbb7e83bb58cc281b0d21a329b13b74): different prefix banks can carry cross-order information lost by a single order. Our ordered three-coordinate staircase similarly uses nested moment prefixes rather than selecting one arbitrary run of group characters.
- [August collapsed-valuation and t-sheet boundary synthesis](https://github.com/eliottcassidy2000/math/commit/72282df907db472f7cf20b935fb4da2059edd20e): exact sheet multiplicities matter separately from full Fourier power. The 16/19 residue-fiber split here is exactly the multiplicity ledger needed for allocating the final three reads.

The same staircase argument is an exact read-cost model for other bounded homogeneous interpolation or rank-register problems, not a proof of their global arithmetic assertions.
