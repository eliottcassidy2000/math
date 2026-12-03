# Center-out colored Collatz and composition of modular colors

## Two colors, not two ways to delete arcs

Let e=+1 or -1 and n>0 be a magnitude. Keep every full Collatz
arc n -> n/2 for even n and n -> 3n+e for odd n (negate the
second sheet for the actual negative integers). Its prime color is
blue iff 4n+e is prime, black otherwise. At stage n we expose
exactly two new odd table sizes 4n-1,4n+1; the stage list is
(3,5),(7,9),(11,13),... and covers all odd moduli starting at 3.
Stage refers to sources; endpoints of exposed arcs may be outside
the revealed magnitude interval. This construction does not
require reduction maps between neighboring sizes.

The genuine analog of metagraph symmetry is a different layer.
For odd m put E(x)=x/2 and O_e(x)=(3x+e)/2 modulo m. Color a
pair of branch histories synchronized only where their endpoints
coincide. The elementary equality is 2x+e=0 modulo m; both prime
and composite rings have precisely one such residue. Its plus
representative is (m-1)/2 and its minus representative (m+1)/2.
The odd choice alternates with m mod 4. For the companion sizes
(4n-1,4n+1) the odd seam representatives are respectively
2n-1 in the plus modular formula and 2n+1 in the minus modular
formula. This local seam sign is crossed relative to the integer
sheet carrying the prime tag. The integer graph retains its
actual edges and the modular fold does not erase the integer parity.

## Product of tables and composition of histories

For coprime moduli a,b, CRT identifies the ring modulo ab with
the product rings. Each ordered multiplication cell and each
affine branch is evaluated in both coordinates. Synchronization
on the product means AND of the two quotient synchronization bits;
asynchrony is OR. Counts of synchronized residues multiply.
This is not a rule saying the resulting modulus is prime.

The whole multiplication table detects compositeness directly:
the row x -> c*x has kernel of size gcd(c,m), so in a prime table
every nonzero row is bijective. In a modulus p^a, the layer of a
product is min(a,v_p(x)+v_p(y)), with v_p(0) truncated to a.
The composite palette is a vector of these layers across coprime
prime powers, while the one-bit number-prime projection is governed
by Omega(ab)=Omega(a)+Omega(b). Mixed prime powers are not direct
products of noncoprime factors.

An L-step word w in E,O_e has endpoint (A_w x+B_w)/2^L, with
A_w=3^(number of O steps). Update (A,B) to (A,B) under E and
(3A,3B+e*2^j) under O at step j=0,...,L-1. For equal-length
words u,w put g=gcd(A_u-A_w,m). They synchronize on exactly
g inputs if g divides B_u-B_w, and on none otherwise, by solving
one linear congruence. For example O^4 and E^4 on the plus
sheet give 80x+65=0 modulo m. Modulo 15 this means x=2 mod 3,
giving five synchronized residues: all residues on the factor 5
and exactly one on factor 3. An equality at the integer level
would be stronger than equality modulo any fixed m.
These histories can be realized as actual finite shortcut
itineraries on two integer lifts of the SAME residue x mod m:
each length L parity word prescribes one residue modulo 2^L
(inductively the last parity toggles when adding 2^(L-1) to
the starting input with the prior L-1 bits fixed).
CRT with m allows each of these lifts independently. They
are not two histories of the same deterministic integer start.

Moving a single odd step from the front to the back of r halvings
makes the endpoint difference +/-e(2^r-1)/2^(r+1). The first
synchronization of these two words is ord_m(2). Under coprime
table composition it is the least common multiple of local
return times. It cannot recognize primes: 17 and 51 both give
8. In the old chain (7,21,63,189), it returns at (3,6,6,18).
Exactly the moduli 9,21,63 first return at 6, by factoring
2^6-1=63 and directly checking the divisors. All are composite.
More generally ord_(3^a)(2)=2*3^(a-1) for a>=1, since
v_3(2^(2r)-1)=1+v_3(r). Thus 21 to 63 adds another factor of
3 without stretching the joint clock; the next factor does
stretch it. This is a concrete timing phenomenon, not a
statement about Chan–Pak Hamiltonian path counts.

## The full modular branch graph: exact SCC structure

On Z/mZ allow both E and O_e at each residue. When gcd(3,m)=1,
both are permutations. Their inverses are positive powers of
themselves, so the generated monoid acts as a group. The two
compositions E O and O E have the same invertible slope and
different intercepts with difference e/4, a unit. Composing
one with the inverse of the other yields translation by that
unit (up to choosing the order of the two compositions).
It generates the entire additive group, so the graph is
strongly connected. This includes composite m with no factor 3.

For m=3^a q, a>=1 and gcd(q,3)=1, the residues not divisible by
3 form one closed SCC of size 2m/3. To route to a specified
target in this layer, O^a resets the 3^a-coordinate to -e,
because O^a(x)+e=(3/2)^a(x+e). Pick j so E^j(-e) gives the
desired unit modulo 3^a; 2 generates the units there by the
order calculation above. The whole suffix E^j O^a is a
bijection modulo q. Before applying it, send the q-coordinate
to the needed preimage by transitivity on the q factor. The
q=1 case is vacuous. Outside the closed SCC, O always enters
it and E preserves divisibility by 3; hence every other SCC
is a pure E orbit. The orbit of x has length
ord_(m/gcd(m,x))(2), with modulus 1 interpreted as length one.
The sole elementary seam is in the closed layer when 3|m.

## Metagraph lift with the identical AND rule

Work with the path-framed tournament tiling, and retain the
identity of each tiling. A blue line is a free-bit complement
pair with both tilings fixed by axis reflection. In a product
of two unexchanged coordinate blocks, fixedness means both
restrictions are fixed. For the actual triangular board, extend
n -> n+2 by adding one path vertex at each end. The new shell has
2n-1 free chords: one reflection-fixed chord (between the two
new endpoints) and n-1 reflected pairs. A labelled old line has
2^(2n-1) lifts, from its shell choices on one tiling; the other
tiling is determined by complement. A black line has no blue
lifts. A blue line has 2^n blue lifts, and all its other lifts
are black. This is a fixed-point rule at the labelled line
level, not a claim about isomorphism class degrees.
The arithmetic analogue: a conflict at a quotient persists at
every multiple, but quotient agreement can split on lifting to
a bigger modulus. Neither assertion identifies a prime with a
reflection-fixed tiling.

For the four known full Collatz cycles based at +1, -1, -5, -17,
the prime-color words are BBK, BB, BKKBK, BBKKKBKKKBBKBKBKBK
at the stated starting points and forward orientation. Keeping
colors rather than projecting to either color preserves these
closed walks. Run check.js for the finite replays.

Reference on CRT (the theorem used for factor composition):
https://www.math.uzh.ch/gorodnik/nt/lecture4.pdf
