# Signed Collatz table graph: literal squares overlap, but arrow rings do not

Use vertices (ε,n) for ε=±1 and n≥1, plus a zero vertex with a loop. The outgoing arrow from (ε,n) goes to (ε,Cε(n)), where Cε(n)=n/2 for even n and 3n+ε for odd n. Decorate it by the multiplication table of order m=4n+ε. The zero loop has the mod-1 table. The two nonzero table families have orders 1 and 3 modulo 4, respectively, and no order is used twice. Zero connects the *table system* (every table has its reduction to the one-cell table), not the directed orbits. Taking this distinction literally keeps outdegree one.

The order-3, 7, 11, 15 arrows on the minus side are 1→2, 2→1, 3→8, 4→2. The plus-side cycle is 1→4→2→1, and its actual plus orders in this convention are 5,17,9. Orders 3,15,7 are its same-index minus-table shadows, not its plus moduli. One can instead use two signs on 4n−1 if both rails must carry these magnitudes, but then forgetfulness of sign identifies two physical orders.

## Central marks and exact gluing

The archived [paired prime rows](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/paired_prime_collatz_20261003.md) supply the exact central blocks. In coordinates a=(m−1)/2 and a+1, the central diagonal entries are 4⁻¹ mod m (for m>1), and the off-diagonal entries are its negative. Thus the two values are n and 3n+ε, with the odd output on the diagonal for ε=+1 and off it for ε=−1. For an even arrow take half the marked n. This is a marked rule, not an unmarked table invariant in an arbitrary representation.

If m′ is the next arrow order on the same rail, then
- for an even step, m=2m′−ε;
- for an odd step, m′=3m+2ε.

In either case gcd(m,m′)=1. The two orders over the same n also have gcd one, since they differ by two. A common unital ring quotient of Z/m and Z/m′ must have characteristic dividing both, so all these adjacencies have only the one-cell common ring quotient (allowing the zero ring).

Yet any two distinct orders m<n have a sharp common *literal* corner. With rows and columns numbered starting at zero and least nonnegative residues, it has side length 1+⌊√(m−1)⌋. All products in the corner are below m. At the next size let b=⌈√m⌉ and take the cell (b,⌈m/b⌉). Its product lies in [m,m+b−1], hence below 2m≤lcm(m,n). Two equal residues there would express the product below the lcm as a common residual value less than m, impossible because the common value would then be the product itself. The next corner is only considered if it fits in both tables; for m=1 or 2 maximality follows directly from size. Above this corner other cells can still coincide.

In particular a fixed crop without table-size metadata eventually stabilizes to ordinary multiplication, while both branches still occur at arbitrarily large indices.

## What the shared table forgets

For the normalized maps Fε with odd step (3n+ε)/2, the first r parities biject with n mod 2^r. One elementary proof splits lifts of a class mod 2^r by 2^r: their first r parities agree, and after r steps their endpoints differ by 3^k, odd, where k is the number of odd steps. Also F−(n)=−F+(−n). Thus two opposite-sign starts x,y have a common length-r parity word exactly when y≡−x mod 2^r. If they must also agree modulo an odd d, the matching class is uniquely y≡x mod d, y≡−x mod 2^r. Starting both rails at the same n, their common prefix length is exactly v₂(n)+1. Compare the classical [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), which handles the full 2-adic map.

Consequence: any prescribed finite parity word occurs at arbitrarily large starts in each prescribed odd residue class, by CRT. No fixed odd reduction or fixed unlabeled crop can certify such a word. This does not prevent a descent proof using growing marked coordinates or signed orbit data. Collatz convergence and the exclusion of other positive cycles are not proved here.

Sanity checks: 2,000 signed arrows for the central values and gcd formulas, and 9,263 distinct-order pairs for the shared literal corner and its first wrap. The proofs above do not require the finite tests.
