# Four signed Collatz twin-prime lanes and Goldbach triples

## The odd multiplication-table seam

For any odd modulus m, write 2^{-1} for the unit in Z/mZ. The two
possible shortcut values at a residue x are 2^{-1}x (even lift)
and 2^{-1}(3x+e) (odd lift), where e=+1 or -1. They agree precisely
when 2x+e=0 mod m. The two normalized representatives are
(m-1)/2 for e=+1 and (m+1)/2 for e=-1. The odd normalized
representative alternates: minus for m=1 mod 4, plus for m=3 mod 4.
This concerns the canonical odd seam, not an assertion that the
whole table belongs to only one signed map. For odd x the paired
moduli 2x-1 and 2x+1 share the same integer seam address x.

## Four twin lanes and four endpoint types

Apart from (3,5), every positive twin-prime pair is (6k-1,6k+1),
k>=1, because it must straddle a multiple of 3. The residues mod 24
for k=0,1,2,3 mod 4 are respectively (23,1),(5,7),(11,13),(17,19).
They are equivalently the pairs of Jacobi signs (2/(6k-1)),(2/(6k+1)):
(++),(-+),(--),(+-), respectively, by the supplement modulo 8.
The (-1/.) signs are always opposite. The exceptional (3,5) has
the same sign pair as lane 2 but is not in the centered residue lane.
The signed odd integer lifts satisfy
T_+(4k-1)=6k-1 and T_-(4k+1)=6k+1, for
T_e(x)=(3x+e)/2 on odd x (and x/2 on even x).
For k odd the two moduli have a common odd canonical seam address
3k; for k even the common address is even, so use the lifted
representatives to see odd seams. The displayed integer shortcut
inputs 4k+-1 apply uniformly in all four lanes.

Separately, on the P2-by-P2 sub-board there are four endpoint
types (Omega(L),Omega(R))=(1,1),(1,2),(2,1),(2,2), counting factors
with multiplicity. The four sign lanes and four factor types are
not interchangeable: all sixteen intersections have explicit
witnesses (check.js). In particular the quadratic characters
cannot substitute for the Liouville values, even within this board.
On the P2-by-P2 sub-board the exact prime-prime indicator is
(1-lambda(L))(1-lambda(R))/4. For Chen primes the left factor
is already known to be prime; the missing coefficient is the bias
of lambda(R) on that weighted family, separately from the phase lane.
Chen gives infinitely many in the union of (1,1) and (1,2), not
infinitely many (1,1).

A finite quotient cannot on its own certify twin primality: for any
admissible residue k mod a fixed wheel W (including any desired
fixed dyadic phase), choose two distinct new primes q,r>3 outside W.
CRT gives k congruent to the prescribed residue, with 6k-1 divisible
by q and 6k+1 divisible by r, on an infinite progression. For large k
both endpoints are composite. A pointwise trace of finitely many
integer-parity steps also only adds a finite dyadic modulus: one more
input bit suffices for each more step under either signed shortcut.

## Additive transfer and the old eleven holes

Use the repo's pair-first board:
https://github.com/eliottcassidy2000/math/blob/main/07-reflections/pair-first-twin-prime-lens-s502.md .
In (6k-1,6l+1) coordinates the gap is 6(l-k)+2 and sum 6(k+l);
the twin diagonal and the mixed-sign Goldbach antidiagonals literally
cross in this grid. The two equal-sign choices give sums 6(k+l)+-2.

Let K be the old twin-center necklace (both endpoints prime) and C
the softened necklace (lower endpoint prime, upper endpoint P2).
Two C centers summing to m simultaneously witness:
6m-2=P+P, 6m=P+P2, and 6m+2=P2+P2. The same two centers give
both representations of the middle number by interchanging which
pair supplies the upper endpoint (they may coincide).

Theorem 1.1 of Grimmelt and Teravainen (arXiv:2508.16400) gives the
first number as a sum of two Chen primes for all but O(X^(1-delta))
targets up to X in the class 4 mod 6. Both summands must be 5 mod 6 unless one is 2 or 3, by enumerating
the prime residues. Summands 2 or 3 can supply only O(X/log X)
distinct sums. Thus the headline theorem on its own gives
O(X/log X + X^(1-delta)) exceptions for the centered necklace,
enough for density one. This proof does not assume distribution of
Chen primes in any fixed lane.
Thus almost every center m admits the same three-term packet
of representations above. This is not the prime-only necklace claim.

Exact scan (check.js): up to m=1,666,666, K+K misses precisely the
11 old values 16,67,86,131,151,186,191,211,226,541,701 from
https://github.com/eliottcassidy2000/math/blob/main/07-reflections/twin-goldbach-necklace-triples-s521.md .
C+C has no misses on 2<=m<=1,666,666. For m=701 use k=8 and l=693:
4204=47+4157, 4206=47+4159=49+4157, 4208=49+4159.
Here 49=7^2 counts as P2 and 4159 is prime.
The anomalous twin pair (3,5) matters only for the exact prime-only
endpoint sumset: adding the new endpoint 3 to the centered set
adds {6} and {6k+2,6k+4 : k in K}; it does not add any large
multiple of 6, hence does not alter the eventual-basis equivalence.

## A finite-wheel identity on every Goldbach antidiagonal

For a prime q>3, the forbidden center residues are F={-1/6,+1/6}
in F_q. For a fixed sum m, allowed k with both k and m-k outside F
number q-4+|F intersect (m-F)|. This is q-2 for m=0,
q-3 for m=+-1/3, and q-4 otherwise (all residues here are modulo q).
It is always positive. Thus every finite odd wheel can be passed in
every target class, independently of any split k mod 4 compatible
with its partner's lane. This is a local statement, not existence
inside the actual interval 1<=k<m, and not an all-prime theorem.
The precise remaining target is a global lower bound on prime-only
solutions on the antidiagonal, not an additional modular lane.
