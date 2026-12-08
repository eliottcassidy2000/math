# The signed Collatz and aliquot hinge at 39–40–41

This extends the [marked 27→41 tournament and chess board](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md),
not its ordinary arc-reversal reading. That board has 27 paths using
neither of two marked contacts, six using each contact alone, and two
using both. The anchors 39,40,41 retain zero, one, or two labelled
copies of the origin after retaining the other 39 addresses. The middle
one is an address count, not an unfiltered tournament Hamiltonian count.

## All-order ternary digit dictionary

Let \(n=3^h\), \(h\ge1\), and \(R=s(n)=(n-1)/2\), where \(s\) is the
proper-divisor sum. The full ternary tree of height h has \(3R\) edges
and \(3R+1\) vertices. There are \(n\) leaves; the internal vertices
are exactly the \(R\) objects counted by \(s(n)\). Indeed, the \(3^j\)
objects at depth j are the packet supplied by the divisor \(3^j\).
Therefore the even/odd status aside, one signed shortcut step reads

\[
3R=\frac{3(n-1)}2,\qquad
\frac{3n-1}{2}=3R+1=\sigma(n)=s(3n),\qquad
\frac{3n+1}{2}=3R+2=s(3n)+1 .
\]

These are obtained by appending \(0,1,2\), respectively, to the ternary
repunit \(R\); they are the rootless tree, rooted tree, and tree plus
one extra mark. At height 3 they are \(1110_3,1111_3,1112_3\).
Here the rootless tree really has \(3+9+27=39\) edges, agreeing with
the previous chess regrouping \(27+6+6\). The equality with the binary
chess budget is special, not extrapolated to higher heights. The two
boundary arms are marked in the tournament, not identified canonically
with specific ternary edges or with divisors.

Concretely the positive shortcut goes \(27\to41\); the minus shortcut
goes \(27\to40\to20\), with odd source rule \((3x-1)/2\) and even rule
\(x/2\). The actual positive Collatz orbit also reaches 40 later,
via the terminal segment \(53\to160\to80\to40\to20\) (unshortened
\(3x+1\) notation). This is a finite coalescence, not a claim about
signed orbits of all ternary powers. The aliquot input yielding 40
is 81, not 27.

## A sharp uniqueness theorem: the prime plus flank and the minus half

Suppose \(n=3^h\), \(h\ge1\), the plus flank \(P=(3n+1)/2\) is an odd
prime, and the minus flank \(C=(3n-1)/2\) is halved to an integer \(m=C/2\).
Then \(\sigma(P)=\sigma(m)\) **if and only if** \(h=3\).
The only such collision is therefore \(41\) against \(20\), both
having full divisor sum \(42\).

Proof: \(P=2m+1\), and primality means \(\sigma(P)=2m+2\). Thus the
collision asks for exactly the earlier excess-two equation
\(\sigma(m)=2m+2\). First, \(h+1\) must be a power of 2. Otherwise
\(h+1=dq\) with odd \(q>1\); dividing the factorization of \(3^{dq}+1\)
by 2 displays \(P\) as the product of \((3^d+1)/2>1\) and the positive
integer quotient \((3^{dq}+1)/(3^d+1)>1\). If \(h+1=2\), \(m=2\) fails.
If \(h+1\ge4\), then 4 divides \(h+1\), and \(80=3^4-1\) divides
\(3^{h+1}-1\). So \(m=(3^{h+1}-1)/4\) is a multiple of 20.
Now \(\sigma(m)/m=\sum_{d\mid m}1/d\ge\sigma(20)/20=21/10\).
For every \(m>20\) this forces \(\sigma(m)>2m+2\).
The remaining case \(m=20, h=3, P=41\) works. In particular this does
not require deciding whether there are other prime plus flanks.

## Aliquot doubling accounts for 40→50

For \(u\) the odd part of \(m\), the proper divisors of \(2m\) split
into the doubles of proper divisors of \(m\) and the odd divisors of \(u\).
Thus \(s(2m)=2s(m)+\sigma(u)\). Here \(m=20\), \(u=5\): the old
\(20\to22\) reading doubles and gets exactly \(1+5=6\) added, giving
\(40\to50\). More generally \(s(5\cdot2^k)=7\cdot2^k-6\).
The six comes from a literal divisor partition, whereas the two
sixes in \(27+6+6\) are marked path fibers; no mapping between those
two sets of objects is asserted. Next \(s(50)=43\) and \(s(43)=1\).
This places the old [43-to-101 square-sum link](../first25_prime_pi_840_clock_20261204/README.md)
after an exact 40→50→43 aliquot route: \(43+101=12^2\).

Run node replay.cjs to check the finite signed orbit and divisor
formulas. The all-order uniqueness theorem uses the divisor bound, not
a search or an assumption about primes.
