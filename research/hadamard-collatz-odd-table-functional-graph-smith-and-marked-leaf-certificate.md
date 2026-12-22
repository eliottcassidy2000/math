# Odd-table carry gluing: functional graph Smith spectrum and an exact named leaf certificate

2026-12-22. This is a finite graph theorem, not a proof of Collatz or an assertion about the announced arithmetic geometry papers.

## Construction

Let f be a finite functional graph (one outgoing arrow per vertex), with each arrow u→v marked by a positive integer a_u. On the signed odd rails use the literal accelerated equations

    2^a_u x_v = 3 x_u + s_u,

where s_u=+1 on the positive Collatz rail and s_u=−1 on the reflected rail. We allow arbitrary integral s_u for the lattice theorem. Define the integer square relation matrix L by row u = 3e_u − 2^a_u e_f(u). Thus the inhomogeneous equation is Lx=−s. Self loops combine terms in one entry. The table modulus for a cycle of length r with total exponent A is M=|2^A−3^r|, always odd and prime to 3. It is the modulus of the closed word's carry, not an independent table chosen at each prime.

## Theorem: complete elementary divisors

Let t be the number of noncycle vertices. For k≥0 let R_k be the number of noncycle vertices possessing a noncycle descendant at distance exactly k (R_0=t). Put R_k=0 after the maximum such distance.

* det L = 3^t ∏_cycles(3^r−2^A).
* At every prime p other than 3, the p-primary cokernel has one cyclic factor of order p^v_p(M) per cycle (omit order one). In particular no 2-primary charge.
* At p=3 the exact number of elementary factors of order 3^k is R_(k−1)−2R_k+R_(k+1), k≥1. Independent of all the individual halving exponents, not just the total exponent.

Proof: order transient vertices before the cycles. The block triangular determinant has diagonal 3 on the transient block and determinant 3^r−2^A per cyclic block (also true for a loop). At p≠3 eliminate the transient block by its unit pivots. For p≠2,3 eliminate all but one cyclic coordinate using the unit arrow coefficients; the last scalar is a unit times 3^r−2^A. At p=2 the entire determinant is odd.

At 3 the cycle blocks are units, so eliminate those first. The remaining block is 3I−N, where N has a single nonzero unit per row with a noncycle parent, and zero otherwise. A diagonal change of basis by 3-adic units along each rooted tree makes every nonzero entry one (the edge weights are powers of 2; there is no cycle in this block). N^k has disjoint, primitive nonzero column supports, so its images are saturated and rank R_k in characteristic zero and modulo 3. The kernel of each N^k consequently surjects onto the mod-3 kernel. Choose a Jordan basis mod 3 and lift each top vector to its corresponding kernel; all lifted chain vectors form a Z_3-basis by the unit determinant test. This gives genuine integral local Jordan blocks. On a block of length k, k−1 unit pivots leave a single 3^k. The ranks give the stated multiplicities by second differences. The sum of the lengths is t.

The perfect split is *loop winding versus branch persistence*: no common odd prime divides the branch charge 3^t and a loop modulus. The number of nonunit ternary factors equals the number of transient leaves (R_0−R_1). Their thicknesses are the barcode obtained by deleting all leaves, repeatedly: the number of bars of length ≥k is R_(k−1)−R_k. For example, two branches of length 2 merging into a single transient parent have noncycle R=(5,3,1,0), factors 3² and 3³, rather than two independent costs 3³.

## Exact marked criterion, not just the determinant

For any path u_0,...,u_h, let A_i=Σ_(j<i) a_(u_j), A=A_h, and C=Σ_(i<h) 3^(h−1−i) 2^A_i s_(u_i). The actual carry equation is

    2^A x_(u_h) = 3^h x_(u_0) + C.

For each cycle choose ONE marked starting vertex and compute its carry C and signed denominator D=2^A−3^r. An integral solution exists on this cycle iff C=0 mod |D|. Indeed the root is C/D and the other cycle coordinates have denominators dividing D (odd) as well as powers of 2 (by forward substitution from the integral root). Hence they too are integers. This is a literal test in a single odd multiplication table: retain the quotient C/D as well as the zero residue.

Now for each leaf w of each transient tree follow the path to the cycle vertex z, with length h, carry C_w and total exponent A_w. Check

    2^A_w x_z ≡ C_w (mod 3^h).

This guarantees its leaf coordinate is an integer. Every internal coordinate on the path has a denominator dividing a power of 3 by backward substitution from x_z, and dividing a power of 2 by forward substitution from x_w. Thus it is an integer. Every transient vertex lies on a leaf path. These checks are necessary and sufficient for an integral solution of the ENTIRE named graph. The determinant is nonzero so the solution is unique. For s_u=±1 integral solutions also have all x_u odd, because 2^a_u is even; hence the stated exponent is exact, not a lower bound. For an actual graph with distinct positive labels, one must additionally test positivity and pairwise distinctness. No residue-only proof of those conditions follows.

This separates the arithmetic cost of a merger from the leaves' marked histories. A descending path can share an odd table cell with a rising one; the quotient and the accumulated exponent are what establish whether they have the same integer label and when the first crossing occurs. The loop congruence alone cannot exclude escaping infinite rays.

## Finite replay

Exhausted all 3413 functions on labeled n=1,...,5, using a_i=1+(code+7i+3f(i)) mod 5, where code encodes f in base n. Compared a fraction-free Bareiss determinant against the product formula, and modular Smith elimination over Z/(3^(n+1)) against the rank second differences. Zero mismatches. Positive 3-adic valuation spectra and counts:

| lengths | count |
|---|---:|
| none |153|
|1|566|
|2|414|
|3|264|
|4|120|
|1,1|591|
|1,1,1|164|
|1,2|636|
|1,1,1,1|5|
|1,1,2|140|
|1,3|300|
|2,2|60|

The following finite replay pseudocode uses exact integers: enumerate f; find its cycles by path repetition; form L; for each k count distinct noncycle f^k(v), v noncycle; compare sorted positive Smith valuations at 3 with the multiset of k repeated R_(k−1)−2R_k+R_(k+1) times. Modular Smith elimination selects a minimum-valuation pivot, swaps its row and column, and cancels below by dividing the pivot and target entries by their common 3-power before inverting the remaining unit modulo 3^(n+1).

## Archive routes, and why they matter

- [Literal signed Collatz merger tables](https://github.com/eliottcassidy2000/math/commit/994a9358ed58987dd54c83d22843649e0f8fcb0f): articulation is a physical shared vertex, not coinciding residues.
- [Unimodular floor-reciprocity divisor board](https://github.com/eliottcassidy2000/math/commit/b1ab43f9839b59323b803576b65e380fc56e13a1): disjoint primitive column support, here in iterated parent maps, is the reason the exact local ranks survive all reductions.
- [Guarded Ferrers geometric carry tests](https://github.com/eliottcassidy2000/math/commit/54039b08648f29cd42ec19f12b914baaaed0b003): the barcode has named carries on every branch, not just a scalar lcm ledger.
- [Kaczynski's integral Jordan comparison](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412): this is the same saturation mechanism applied to an actual functional graph. Here the exponent labels affect only the loop moduli and the transports of the marked residues, while branch Smith thickness follows from the graph.

For #151, the transferable lesson is precise: if a selected successor relation has a functional geometry, a cycle/branch decomposition is exact; but multiple permissible successors must be retained until the choice is justified. A single scalar determinant or independently chosen local branch cannot certify global existence.
