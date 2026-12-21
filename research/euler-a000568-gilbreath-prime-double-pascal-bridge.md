# Prime-double A000568 digits are an exact input to the Gilbreath parity array

This joins [the four-bit prime-double theorem](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/erdos-a000568-four-bit-prime-doubles-coxeter-overlap.md), [the Coxeter phase shelves](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/heraclitus-a000568-coxeter-phases-and-three-binary-digits.md), and the [Gilbreath Rule-90 separation](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/gilbreath-rule90-separated-orders.md). A000568 counts unlabelled tournaments, not the converse-folded tilings or Hamilton paths.

Let p_i be consecutive primes starting at any prime at least 7. Put U_i=A000568(2p_i)/2^p_i, b_i=U_i mod 2, and g_i=(p_(i+1)−p_i)/2. The tournament four-bit theorem says, with x_i=(p_i−1)/2,
[
U_i\equiv\begin{cases}3x_i&x_i\text{ even},\\14-x_i&x_i\text{ odd}\end{cases}\pmod{16}.
]
In particular b_i=x_i mod 2. This first surviving *normalized* digit is exactly the odd-prime residue mark previously used as the prime-rank input, since chi_4(p_i)=1−2b_i. Write D for adjacent absolute difference. At every depth d≥0 and position i one has
[
(D^d g)_i\bmod 2
=\bigoplus_{j\subseteq_{\rm bits}(d+1)} b_{i+j}.
]
Here j runs over binary submasks of d+1. The initial half-gap is the XOR of two adjacent b's. Absolute differences reduce to ordinary forward differences mod two, and Lucas's parity formula supplies the displayed support. The order is **d+1**, not d, because one difference already makes the gaps. For d=2^h−1 only the two tournament endpoint bits survive. For h≥2 and d=2^h−3 every even offset from 0 to 2^h−2 survives. Beyond the finite threshold p≥7 the identity uses no approximation and transfers every parity certificate to the identical labelled tournament-digit observer.

## Four digits keep the modular carry, not the comparison direction

Write r_i=U_i mod 16. The inverse read is F(r)=11r mod 16 for even r and 14−r mod 16 for odd r. Thus the same observer produces
[
g_i\equiv F(r_{i+1})-F(r_i)\pmod{16}.
]
For example primes 7,11,13,17,19 give normalized tournament nibbles 11,9,2,8,5, and half-gaps 2,1,2,1. Their first row of absolute differences is 1,1,1 and the second row is 0,0. The two-endpoint identity at depth 1 gives 1,1,1 without reading the middle tournament bits at those sites.

There is an exact signed recurrence when the comparison direction is kept. If e_(i,d)=sgn((D^d g)_(i+1)−(D^d g)_i), with zero allowed at a tie, the next modular entry is e_(i,d) times the adjacent signed difference mod 16. A comparison sign is irrelevant exactly when the signed residue is 0 or 8. At every other residue it selects between two distinct outputs. In particular it is never needed mod 2, and at any higher dyadic precision it is unnecessary precisely at the zero and half-period residues. This distinguishes the Rule-90 layer from higher binary carries without claiming either sees the actual integer heights. With an independently supplied common gap cap ≤16 the initial residues do determine all initial positive half-gaps: choose the unique positive representative in [1,16]. The unbounded prime problem has no such cap.

## Global parity extension is a marked sparse sieve row

For every odd m≥7, the [co-prime two-cycle shelf](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/erdos-a000568-four-bit-prime-doubles-coxeter-overlap.md) gives U(2m) mod 2 = phi(2m)/2 mod 2 for m≥7. Indeed all odd coprime splits contribute one and every other shelf vanishes mod two. As phi(2m)=phi(m), the bit is 1 precisely for m=q^a with q≡3 mod 4 prime. Thus the integer-index board naturally reads prime powers rather than consecutive prime adjacency. Removing the repeated prime powers changes O(sqrt X) entries through X: squares cost ≤sqrt X, and the exponents a≥3 cost O(X^(1/3)log X). For a fixed Pascal order t the change in that entire board is supported on the union of at most 2^popcount(t) translates of those changed entries. This is a direct finite-error transport bound, not a way to deduce adjacency or prove Gilbreath.

## What this does not identify

The number of unlabelled tournaments has supplied an exact observable of the prime rank tape, not a proof of its adjacency constraints. The MRB signed Hankel pivot sequence is a separately indexed binary observer and cannot simply be identified with these A000568 digits. What genuinely transfers is the algebra of an XOR read and the separation of a parity layer from a missing direction or signed comparison.
