# Cullen–Woodall, Zsigmondy and Carmichael: a two-way marked dictionary

December 8, 2026. The all-order results here are an explicit two-spoke tournament
move and its inverse on a dyadic center, the separation of two arithmetic
mirrors, a finite-prime Korselt decoder, and a physical signed Fermat reader.
None asserts universal Chan–Pak coverage, a sixth Fermat-prime obstruction, or
a classification of all Cullen/Woodall Carmichael numbers.

## 1. A physical dyadic fork, not just two counts

Let the transitive spine be 0→1→…→s, with every forward arc. Add x and
let U be the sites x beats. Define w(d)=2^(d−1)+[d=1]. The Hamiltonian count is

    h(U) = 1 + sum_{j in U, j<s} 2^(s−j) − sum_{i<j in U} w(j−i).

Indeed, split a path at x and put each side in spine order. If i is the last
before x, it must be outside U; if j is the first after x, it must be in U.
For j<i the intervening sites are freely assigned to either side, giving
2^(i−j−1). For i<j the sides cover the spine only when j=i+1, giving one.
Include the two endpoint contributions [0 in U]+[s not in U] and expand.
Consequently, **the mixed second difference of two added U spokes at distance
d is −w(d), independent of the whole rest of the mask.** This is a reusable
local calculation, not an assertion that the two individual moves balance
in any exterior.

Start at U={0}, whose count is 2^s+1. For s≥4 take j=floor(s/2), k=s+1−j.
Both are in 2..s−1. Individually the two flips change the count by
D_j=2^(s−j)−2^(j−1) and D_k=−D_j. Their distance is 1 at even s and 2
at odd s; w is 2 in either case. Hence together they land at 2^s−1.

This choice is **forced** among edits adding two spokes in 2..s−1 to {0}
and lowering its count by exactly 2. For d=k−j:

    (1+2^d)(2^(s−k)−2^(j−1)) = 2^(d−1)+[d=1]−2.

At d≥3 the right side is strictly between zero and 1+2^d, which is
impossible. At d=1 or 2 it vanishes, forcing j+k=s+1. Thus there is an
inverse rule, not a bank of favorable finite examples. This "two carry
lengths" effect starts from the equality w(1)=w(2)=2; for larger separations
the mixed interaction no longer costs just one odd-number step.

### Literal path dictionary and returned addresses

For U={0}, there are the two x-endpoint paths and one middle path for each
nonempty B⊆{1,…,s}: the increasing list B, then x, then its increasing
complement (which includes 0). After adding j,k to U, leave this path
unchanged unless r=max B equals j or k. In the exceptional case reflect
B\{r} by b↦s+1−b. Set q=s+1−r, so q is the other flipped site. The reflected
set S is a subset of {q+1,…,s}. Put x just before q on the new path:
if S is nonempty the before-x set is {0,…,q−1}∪S; if empty it is
{0,…,q−1} with last element q−1. In either case the after-x set starts
at q. Discard this address just when the last before x is itself a flipped
site. Increasing order on both sides gives an explicit inverse: recover q,
read the part of the before-x set above q, and reflect back. The two
discarded B's are exactly:

* even s: {j}, {j,k};
* odd s: {j,k}, {j,j+1,k}.

Both original endpoint paths survive. This proves a marked correspondence
that fixes the unchanged paths and discards only two named addresses,
rather than an arbitrary matching of two finite sets.

For the plus rail label one end by the empty bit word of length s (all
zeros), the other by a star, and the middle paths by nonzero words of
length s. For the minus rail label the two surviving ends by the two
discarded nonzero words. Thus the plus rail has {star} plus all length-s
words, the minus rail just the nonzero words. Appending a bit and keeping
one star implements m↦2m−1 on the plus rail; appending a bit and including
the one new word 0^s1 implements m↦2m+1 on the minus rail. The graph move
on the plus rail appends one spine site; the minus rail appends one spine
site and moves one central contact right by one position (two arc flips).
These are bijections through marked addresses, not claims that the maps
commute with induced deletion or give both children from every source.
The earlier [63 binary fork](../chanpak_63_binary_fork_clone_20261208/README.md)
proved an obstruction to arbitrary induced continuation from its specified
127 source; the present moving-contact representation does not assume it.

### What this gives on the actual Cullen/Woodall diagonal

For n=2^r, the index coefficient is itself a binary shift:

    n·2^n = 2^(2^r+r).

All these neighboring Cullen/Woodall counts occur on one marked spine for
r≥2. At n=1 both 1 and 3 occur. At n=2 the pair is (7,9), and 7 is a known
global hole, not a problem a different spine would fix. At n=4 the pair
is (63,65); at n=8 it is (2047,2049). On the n=4 pair, the intermediate
counts are 65±4=61,69, so the orders give 63→61→65 and 63→69→65.
On the previous labelled 63 board these use spokes of vertex 4. Deleting
that vertex leaves the transitive order (6,7,5,3,1,2,0), where the
reinserted vertex initially beats spine positions 0,3,4. 

The general diagonal is wider than this power-of-two subfamily. For example
n=6 has (W_6,C_6)=(383,385). A literal two-apex, order-nine witness differs
by just the arc on {2,8}; outgoing masks (bit j means an arc to j) are

    383: (254,508,376,368,224,320,128,300,81)
    385: (254,508,120,368,224,320,128,300,85).

The shared path set has size 336, with 47 lost and 49 gained. Separately,
385 admits a 10-vertex witness obtained by cut masks 1 and 2 in sequence on
the earlier 63 board A=(16,5,17,7,74,31,175,63), with intermediate count
103. The 383/385 one-edge move is not asserted to be closed under reuse.

## 2. Primitive order, moving index, and which mirror was used

For an odd Q and a base b coprime to Q, write Y_n=n b^n, d=ord_Q(b),
and L=lcm(Q,d). The 2-by-2 Jordan transfer with diagonal b and upper entry b
has upper entry Y_n after n steps. The full return has length L. For the
signed divisibility events W (Y_n=1) and C (Y_n=−1), **L is also the least
positive period of either event**.

The [earlier triangular CRT argument](../simplex_tournament_mod18_20261205/CULLEN-WOODALL-BALANCED-LEMOINE.md)
gives the forward/backward recipe. At a prime p^e||Q, keep the lower-prime
coordinates of n, so the period modulo p is fixed by ord_p(b)|p−1.
A p-adic increment at precision i in that phase changes the i-th digit
of Y with nonzero multiplier b^n: if n'−n is divisible by both p^i and
ord_p(b), then b^(n'−n)=1 mod p^(i+1). Process primes in increasing order
and recover the p-digits one at a time. All the digits not read by the
target, including high digits at primes also appearing in Q, can be fixed
as quotient-digits of the CRT representatives on L. This gives exactly
L/Q solutions to each target modulo Q, as well as the exact backward
decoder. If a translation by t preserves a unit-target event, all its
orbits have length L/gcd(L,t); their union has L/Q elements. Thus Q|t.
Evaluating the event at one returned index gives b^t=1 mod Q, so d|t.

There are two genuinely different mirrors:

1. A **global shift** taking every Y_n to −Y_n requires t=0 mod Q and
   b^t=−1 mod Q (set n=0,1); these suffice. In the product of cyclic
   subgroups generated by b, this is possible iff the 2-adic valuations
   of ord_(p^e)(b) are all equal and positive. Indeed t must equal half
   the local order modulo the local order, and these congruences are
   compatible exactly under that test. Since Q is odd and each local
   order divides the global order with an odd quotient under this
   condition, t=L/2 works. The same test is necessary even if one only
   asks for a universal translation of numerical readings, not
   only the existence of a pointwise CRT correspondence.

2. A **same-phase mirror** sends one unit hit to the opposite one
   while retaining n mod d. At a unit hit the coefficient must then
   change sign mod Q. CRT says this is possible iff gcd(Q,d)=1:
   n is a unit mod Q, and 2n cannot vanish mod a nontrivial odd
   common divisor. When possible, the map is given by n'≡−n mod Q
   and n'≡n mod d, and is an involution even on nonunit hits. When
   neither mirror is possible, the triangular decoder can still
   retain its truly free digits while changing the coupled phase.

The local orders below give all four possibilities near the original fork.

| Q | Local 2-orders | d | L | Global shift | Same phase |
|---:|---|---:|---:|---|---|
| 63 | 6 at 9, 3 at 7 | 6 | 126 | none | no |
| 65 | 4 at 5, 12 at 13 | 12 | 780 | 390 | yes |
| 125 | 100 at 125 | 100 | 500 | 250 | no |
| 127 | 7 at 127 | 7 | 889 | none | yes |

At 63 the Woodall hits are 4 and 65 mod 126; Cullen hits are 31 and 110.
In particular, 126 is both the physical binary fork center 2·63 and the
exact least divisibility period of the 63-prime-power packet. The reason is
lcm(63,6)=126, not a connection forced for general m. The phases cannot be
arbitrarily interchanged: 63 is the only member of this 2-by-2 table with
neither operation.

For fixed coefficient a and exponent n, the Riesel/Sierpiński rails
a b^n±1 have one phase class mod ord_p(b) per sign when the corresponding
target ±a^(-1) belongs to <b>; a single prime sees both signs iff at least
one sign is in that group and its order is even. On the moving-coefficient
rails n b^n±1 there is instead one independent coefficient residue at
every local unit phase, recovered above. [Zsigmondy wheels](../two_three_wheels_synthesis_20261116/WHEELS.md)
supply **prime** order lanes for the coefficient-one rail: for base 2,
each order d≥2 occurs except d=6 (Bang–Zsigmondy). For 2^s+1 this gives
an exact-order 2s prime except s=3. The linked gaps meet literally in
2^6−1=(2^3−1)(2^3+1)=7·9, where the constituent orders are 3 and 2.
Modulo 63 the whole unit orbit nevertheless has order 6. Accordingly
"a new order of the product" and "a new order at a prime" are distinct.

## 3. Carmichael: which order dictionary is being queried?

For N=Y_n+sigma, sigma=±1, let p^a||N. A base-b Fermat return at this
factor tests ord_(p^a)(b)|N−1 (for b a unit). Korselt requires instead
a=1 and p−1|N−1, plus compositeness for the Carmichael label. Converting
a measured factor into a test on the original index gives, at base 2:

* Cullen: p−1's odd part divides n, and its 2-part is no larger than
  2^(n+v2(n)).
* Woodall, n≥2: v2(N−1)=1, so p≡3 mod 4 and the odd part of p−1 divides
  n·2^(n−1)−1.

Here is a finite-bank converse, extending the triangular decoder to
joint factor/successor constraints. Select a nonempty finite list P of
odd primes, require each to divide N exactly once, and set
M=lcm{oddpart(p−1):p∈P}. Every selected local Korselt test can pass on
arbitrarily large indices iff:

* no selected prime divides M (equivalently none divides another
  selected prime minus one);
* on Woodall all selected primes are 3 mod 4.

Necessity: a test sets Y=1−sigma mod M, while selected divisibility sets
Y=−sigma mod p. The values differ by 1. Sufficiency: by CRT choose
any of the p−1 permitted residues mod p² over Y=−sigma mod p,
and Y=1−sigma mod M, then pull back by the triangular decoder. The
2-adic conditions on the Cullen side are automatic at large n.
The exact natural density of this finite success packet is

    (1/M) product_{p in P} ((p−1)/p²).

This density certifies only the assigned primes. The unassigned factors
still have to satisfy Korselt. This is the reverse direction the prime
clock alone does not provide. Example: the old
[three-hit 7 lane](../cullen_woodall_abc_overlap_20261207/README.md)
starts at n=4 mod 21 with W_n,C_(n+1),C_(n+2) all multiples of 7.
The middle index is 2 mod 3, so its Cullen value fails Korselt at 7
on the **entire lane**; the last index is 0 mod 3, so the congruence
part of Korselt at 7 passes there. The first Woodall index passes
the congruence part at 7 exactly when n is odd; n even also makes
3 divide W_n, a direct 3→7 conflict. Squarefreeness is additional.

On a coefficient-one rail, order mod 2^s−1 is exactly s (smaller
exponents are excluded by size). The order mod 2^s+1 is exactly 2s:
it divides 2s but any proper divisor is at most s and cannot be an
order by size. Therefore the base-2 return on the minus side is
equivalent to s | 2^s−2. On the plus side it is equivalent to s being
a power of two. This also excludes Carmichael status of every
Cullen value indexed by 2^r with r≥1: s=2^r+r lies strictly between
two consecutive powers of two, so these values are composite by the
odd-factor exponent identity and fail even the base-2 test.

On the minus side W_8=2047=23·89, with s=11, passes the base-2 test
but fails Korselt at 89. Likewise the exponent-lift m↦2^m−1 carries
both the base-2 pseudoprime 341 and the Carmichael number 561 to base-2
pseudoprimes, not to Carmichael numbers: both exponents are multiples
of 11, so 89 divides both results, and the results are 7 mod 8.
Thus base-2 pseudoprimality propagates in a direction that universal
clone invariance does not. For context, the fixed-Cullen-coefficient
[Cilleruelo–Luca–Pizarro theorem](https://arxiv.org/abs/1305.3580)
proves finiteness for each fixed odd coefficient and identifies 27
as the first coefficient admitting any Carmichael value. This does
not bound the moving diagonal.

## 4. A signed Fermat primality reader on one small marked core

The archive's [physical Frobenius criterion](../session260_quasiperfect_chanpak_20261111/bridges/RESEARCH.md)
identifies a prime or Carmichael modulus m by invariance of every
Hamiltonian count modulo m under transitive cloning of size m. It has
two small concrete constituents: clone the root in the directed
triangle, or clone the root that beats a1,a2 and loses to b1,b2 above
the transitive spine a1<b1<a2<b2. Write h2(t),h3(t) for the resulting
literal counts. Splitting clone runs into one, two, or three gives

    h2(t) = 2^t + 1;
    h3(t) = 9 + 10(2^t−2) + 2(3^t−3·2^t+3)
           = 2·3^t + 4·2^t − 5.

The coefficient vector (9,10,2) is inherited and independently checked
in the replay at several clone sizes. The signed difference
h3(t)−4h2(t)=2·3^t−9 cancels the doubling term exactly.

For a Fermat number F=2^e+1, e=2^r, r≥1, put t=(F+1)/2.
[Pépin's test](https://people.maths.ox.ac.uk/greenbj/papers/numbertheory-2019.pdf)
then becomes

    F prime  iff  h3(t)−4h2(t) ≡ −15 (mod F).

Indeed 3 is a unit mod F and 3^((F−1)/2) must be −1. For prime F it
is −1 by quadratic reciprocity (F≡5 mod 12). Conversely the negative
half-return forces the order of 3 mod every prime factor p to equal
F−1, a power of two, so p≥F. For r≥2, t≡1 mod 2e gives 2^t≡2
mod F, so **a single literal tournament reader suffices**:
F is prime iff h3((F+1)/2)≡−3 mod F. The 3-term is a true three-run
readout, not a renaming of the two-run seam.

For F_5=4294967297, h2(F_5) still returns to h2(1)=3 modulo F_5.
But h3((F_5+1)/2) has residue 61945821, not −3. Both the
old Fermat-block count h2(32)=F_5 and the new physical dyadic sibling
construction work regardless of factorization. What fails is the
signed arithmetic return read from the construction. The moduli
63,125,127 give h2(m)−h2(1)≡6,55,0 respectively; at 125 even the
prime readout mod 5 passes while precision mod 25 exposes the defect.
This separates actual counts, clock phase, prime-power precision,
and universal continuation.

## Replay and scope

Run node replay.cjs in this directory. It checks the two-spoke polynomial
and literal path bijections, earliest arithmetic clock examples, the two
383/385 witnesses and actual changed path family, and the modular Fermat
readers. Only the arithmetic of the displayed tests and the named
constructions is certified. The remaining selector problem is to vary the
spine/source so that its **actual center** is prescribed, while retaining
opposite first differences and a mixed correction of exactly two. The
finite-factor arithmetic test cannot supply that physical splice on its own.
