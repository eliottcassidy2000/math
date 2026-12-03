# A golden number system for the two-bank Moore equation

This combines the [two-bank Moore obstruction](../moore_loop_insertion_tworegular_obstruction_20261203/README.md),
the [F=U+S divisor classification](../chanpak_moonshine_prime_blocks_20261118/DIVISOR_GOLDBACH_BRIDGE.md),
and the [Fibonacci staircase](../ferrers_zeckendorf_stripe_lanes_20261203/README.md).
The field and residue system below are choices built from the
two-bank arithmetic. They are not restrictions on arbitrary
degree-57 candidates apart from the already excluded two-bank
recipe.

## Two exact readings of the roots

The geometric equation is d²-10d+21=(d-3)(d-7)=0. Put
(p,q,r)=(2,3,7). The three old shapes select the addresses
2, 8, 84. For 84, F=10 proper nontrivial divisors, U=3
prime proper divisors, and S=7 squarefree
proper nontrivial divisors. The prime divisors also lie in the squarefree inventory;
this is a counting identity, not a disjoint partition. Thus
F=U+S, and the equation is
d²-Fd+qr=0, with the roots U,S equal to the chosen odd
primes. This is an exact specialization of the prior
divisor identity, not a derivation of the geometry from
the divisor counts. Other p²qr have the same F,U,S.

Independently, write phi=(1+sqrt(5))/2. The two permitted
degrees are the traces of the first two positive norm-one
unit powers:

    Tr(phi²)=3, Tr(phi^4)=7.

Squaring a norm-one unit transforms its trace by t -> t²-2:
3 -> 7 -> 47, not 57. More generally the even Lucas
traces (2,3,7,18,47,123,...) satisfy c_(k+1)=3c_k-c_(k-1)
and c_i*c_j=c_(i+j)+c_(|i-j|). This is a genuine golden
addition formula behind the sequence, not a graph recursion.
The degree-57 candidate is not a trace in this family.
In the Moore spectral parameter t with 4d-3=t², the
two-bank gate becomes (t²-9)(t²-25)=0 or
(t²-17)²=64. Thus 9 and 25 sit symmetrically about the
Fermat prime 17 with gap 8=2^3; the degree-57 parameter
t=15 does not pass. The equality is a coordinate change,
not a new Fermat-prime existence statement.

## The system: carry, value, phase

Use Z[phi] with phi²=phi+1. A legal Zeckendorf word
epsilon_j (no consecutive ones) stores a+b*phi with
a+b*phi=sum epsilon_j phi^j; its ordinary integer
readout is a+2b=sum epsilon_j F_(j+2), where F_1=F_2=1.
Reading most-significant digit first gives the exact
Horner register (a,b)->(b+epsilon,a+b); set epsilon=0
for multiplication by phi. Digit values
and scalar phase clocks are distinct data. In particular
the three nonzero states 1,phi,phi+1 modulo 2 cycle
under the zero appending/shift map. These can be given
three names, but they are not automatically the stripe
colors by least Zeckendorf rank.

The bases 2,3,7, all inert for x²-x-1, give F_4,F_9,F_49
respectively. Their larger addresses are read in the
finite ring Z[phi]/m, and their projective phase discards
multiplication by an invertible scalar in Z/m. Work with
primitive vectors only for projectivization (at least
one coordinate is a unit at each local prime).

| address m | full phi period | projective period | projective orbits |
|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 |
| 8 | 12 | 6 | 2 |
| 4 | 6 | 6 | 1 |
| 3 | 8 | 4 | 1 |
| 7 | 16 | 8 | 1 |
| 84 | 48 | 24 | 8 |

For 3 and 7 inertia gives phi^(ell+1)=-1 by the norm.
Since ell+1 is a power of two, the full order is
2(ell+1), and the first scalar occurs at ell+1
(the scalar subgroup has order ell-1, whose two-part
is 2). This proves the same clock statement for any
inert odd Mersenne prime. For 4,8 use phi^3=1+2phi,
phi^6=5+8phi and square again. On any primitive local
vector v the vectors v,phi*v form a basis, by irreducibility
modulo the local prime. Therefore a power fixing the
projective vector must act as a scalar on the whole
local ring; all projective points have the stated period.

At 84 the Chinese remainder factors are 4,3,7. The
local projective lines have respectively 6,4,8 points,
one rotating cycle each. The joint register has 192
points and orbit length lcm(6,4,8)=24. In local phase
indices (i4,i3,i7), its two lasting relative readouts are

    (i4-i7 mod 2, i3-i7 mod 4).

They distinguish the eight diagonal orbits: the common
phase can be solved by CRT exactly when compatibility
mod gcd(6,8), gcd(4,8) and gcd(6,4) holds; the latter
condition follows from the first two. This gives a small
complete quotient, not an assumption that many passes
around the clock erase relative phase.

## An exact modular alias test, and the integer carry it loses

The two-bank polynomial vanishes modulo 84 precisely on

    3,7,21,31,45,49,63,73.

Modulo 4 it asks only for oddness, modulo 3 for 0 or 1, and
modulo 7 for 0 or 3. The zero-mod-7 rail is 7,21,49,63,
while d -> 10-d reflects it into 3,73,45,31 (mod 84).
Equivalently those first-rail numbers are the two families
7+42t and 21+42t. On these families the *integer carry*
(d-3)(d-7)/84 is respectively

    21t²+2t         and       21t²+16t+3.

Thus 7,21,49,63 have carries 0,3,23,40. The mod-84 phase
test forgets these differences. The arithmetic alias set
and the projective golden quotient both have eight elements
and can be labelled with three bits, but this is not a
canonical correspondence between their different actions.
In particular the alias rail puts the two proposed Chan–Pak
gaps 7,21 alongside attainable 49,63, so the alias test
does not distinguish the tournament path counts. Keeping
an integer carry when needed is the same conceptual lesson
as keeping an exact pair sum in the centered-pair relay.

Replay: node check.js verifies the clock table, all
projective orbits, the CRT aliases and the two-counter
Zeckendorf readout.
