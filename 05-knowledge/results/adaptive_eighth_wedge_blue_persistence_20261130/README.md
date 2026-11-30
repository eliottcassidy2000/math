# An adaptive one-eighth atlas: overlap, gap periodicity and port-safe edits

**Status:** proofs at all sizes and an order-five counterexample checked
by direct canonicalization. No proof of positive Chan–Pak completeness.

## 1. Two adjacent multiplication tables recover a tile exactly

Use a fixed Hamilton word 0,...,m+1 and the published
[signed multiplication wedge](../ramanujan_collatz_eighth_wedge_20261130/README.md)
W_m={(a,b):1<=a<=b<=m} at odd modulus q=2m+1. A tile is
the free chord (a-1,b+1). Reflections of either multiplication-table
index and transposition recover the nonzero table entries; ordinary
orientation bits are additional data. The count fraction is
(m+1)/(8m), not literally one eighth on the diagonal.

Growing the path by one site gives two embeddings into W_(m+1):

    L(a,b)=(a,b),                 R(a,b)=(a+1,b+1).

The first keeps the old window at the left, the other at the right.
Their overlap is 2<=a<=b<=m and they miss only (1,m+1), the outermost
new chord. If tau_m(a,b)=(m+1-b,m+1-a) then tau_(m+1)L=R tau_m
and tau_(m+1)R=L tau_m. Thus one step exchanges charts, whereas
adding one site at each end gives a genuinely equivariant embedding.

There is a lossless decoder requiring only *three stored entries*, even
at composite moduli. At the original tile read P_0=ab mod q; at its two
parent images read P_L=ab mod (q+2) and P_R=(a+1)(b+1) mod (q+2).
Then

    s=a+b is the least residue of P_R-P_L-1 mod (q+2),
    p=ab is the least CRT representative of (P_0,P_L) mod q(q+2).

Indeed 2<=s<=2m<q+2, gcd(q,q+2)=1, and p<=m^2<q(q+2).
The unordered endpoints are the roots of x^2-sx+p (or solve
b-a=sqrt(s^2-4p)). This recovers the tile address, not its
orientation. It fixes a genuine one-level alias: at m=12, q=25,
(1,11) and (6,6) have the same exact sum and modular product.

The exact pair state (s,p) serves both arithmetic walks:

* The square-sum edge test is s a square, not p a residue class.
  Reflecting both labels across an integral sum k, x->k-x,
  sends (s,p) to (2k-s,p+k(k-s)).
* A common affine map x->A x+B sends (s,p) to
  (A s+2B,A^2 p+ABs+B^2). This applies to an odd-residue Collatz
  observation with A=3/2^v, B=+/-1/2^v only after specifying the
  *same* sign and halving count v for both sites. Actual successive
  integer Collatz steps need not use this common branch.
* The signed-table quotient itself does not carry the additive shift.
  Modulo 11, the pairs (1,2) and (-1,2) share the same signed wedge
  address. Under x->3x+1 their new absolute sorted addresses are
  (4,4) and (2,4). This is a loss of sign, not a defect of CRT.

The complement of an entire tiling still means reversing all its
free bits. Arithmetic transport of a tile address is not a replacement
for that operation.

## 2. Blue persistence is an exact reflection-periodicity law

Fix a blue tiling t, meaning its bits are tau_m-invariant. Keep its
actual old bits in the left window of W_(m+h), adding h new sites
at the right. On a difference row d=b-a of old length ell=m-d,
the parameter a ranges from 1 to ell. The old reflection is
r0(a)=ell+1-a, the new one r1(a)=ell+h+1-a. Wherever both
r1 and r0 refer to old positions, their product is translation by h.
This is exactly the square-sum identity R_(k+h) R_k(x)=x+h,
now applied to contacts rather than to path totals.

**Theorem.** A blue extension exists iff each old row is h-periodic
on its finite overlap, i.e. t(a+h,b+h)=t(a,b) whenever both old
sites exist. Necessity follows by composing reflections. Conversely,
if r1(a) is an old site then a>=h+1 and r1(a)=r0(a-h), so the
periodicity and old symmetry give consistent values for both sites.
Any new reflection orbit meeting the old board is forced, and
every other orbit supplies one free bit.

For an old row of length ell the entirely new part stable under
the new reflection is the interval [ell+1,h], when nonempty;
it contributes ceil(max(h-ell,0)/2) free bits. The genuinely new
rows have lengths h,h-1,...,1 and contribute ceil(length/2) each.
This gives the exact extension count for arbitrary one-sided h.

For h=1 the old tiling must be **constant along each chord-gap row**,
and then there are exactly two extensions, differing only on the
new outermost chord. At W_m just 2^m symmetric tilings can persist
one more step in a fixed left window, out of
2^floor((m+1)^2/4) symmetric tilings in all. The same is true at
the other end. If one site is added at each end instead, any old
blue tiling extends in exactly 2^(m+2) blue ways: one new symmetric
outer pair in each old row, and one bit on each of the two new rows.
These are literal tiling extension counts, not counts modulo
tournament isomorphism.

Repeated one-sided persistence produces a Toeplitz tournament:
backward orientation depends only on the vertex gap. A nontransitive
member is strong, since a reversed gap g creates directed cycles on
all intervals i,...,i+g, and these overlapping cycles cover the path.
After it is nontransitive, its Hamilton count strictly increases
at each further blue-persistent extension. Indeed the new vertex
is in a directed triangle, and the positive
[odd-cycle packing formula](https://arxiv.org/abs/2307.05569)
preserves every old pack and adds at least that new triangle.
Thus padding and exact count persistence should not be inferred
from nested blue charts. Two-sided growth permits many more carry
bits without this one-sided periodicity constraint.

## 3. Equal colored degrees do not force the metagraph

Keep the actual isomorphism classes of all order-five tilings,
their converse map tau, and the existing blue pairs. A black
line is normally {x,phi(x)}, where phi flips all free bits.
Number the free chords lexicographically, starting at bit zero.
The native black pairs

    (1,62), (14,49), (28,35), (31,32)

form two tau-orbits. Replace them by

    (1,49), (14,62), (28,31), (32,35).

The replacement matches exactly the same eight slots, remains
tau-equivariant, and even respects bit-weight parity as the old
black pairs did. It leaves each *ordinary* class's blue and
black degrees unchanged, and hence also all merged degree
data, line counts and reflection rules. But it removes two black
self-loops from the unique 13-slot merged node. The colored
quotients cannot be isomorphic even after discarding the class
names. The replay canonically labels all 64 tilings under S_5
and checks the switch.

This is not a new physical metagraph. It refutes uniqueness from
slot counts and symmetry constraints alone. One additional rule
that restores uniqueness is **commutation with all single-bit
toggles and a prescribed image of the all-forward board**. In fact
if F commutes with every bit toggle, then for a subset S of toggles,
F(S(0))=S(F(0)); hence F is translation by its value at zero.
Taking zero to the all-backward free board forces bitwise
complement. Equivalently complement is the unique partner at
full Hamming distance. These are arc-operation axioms, not just
degree conditions.

## 4. An actual port-affine rule and its boundary

In the [square-sum port packet](../../../session211/square-sum-port-bridge/PROOF.md),
a new degree-two site with ports u,v joins a compatible
two-component path cover. This makes Q23 and Q25 have scalar counts
3 and 10, so a general scalar map H=1+2p would demand the two
[excluded counts](../census_free_gaps_and_collatz_flags_20261130/README.md).
Even outside those failures, it has not been shown that arbitrary
square-sum path counts supply every desired integer index.

There *is* a native affine rule at the central new chord of a
two-sided extension. Given nonempty T on r sites, add a source u
and sink v, then flip just u->v. A path either avoids the resulting
v->u, in which case it is u, path(T), v, or uses the consecutive
block v,u. In the second case its prefix and suffix are a path
of T[S] and of T[V\S], including empty sides. Thus

    H_after = H_before + 2 K(T),

where K counts unordered complementary two-path covers, pairing
the orders (the halves are disjoint, so they cannot agree for
nonempty T). This is the known canonical gate in
[Session 211](../../../session211/score-permutohedron/PROOF.md)
read as an actual one-arc response. If T is self-converse in the
chosen frame, both extensions stay reflection-symmetric. The
arithmetic is a two-cover signal, not a square-sum chain count.
Moreover 2K(T)>=(r+1)H(T), by cutting each Hamilton word in each
of its r+1 positions, a distinct ordered cover each time. This
rules out a +2 response on this most symmetric newborn chord
for r>=2 even though the chord is geometrically available.

The constructive lesson: retain the two ancestral windows and
the actual contact pair. A viable inverse needs compatible
two-cover states, not just enough tiling slots or a scalar
identification with a square-sum count. The adaptive atlas above
recovers each tile and classifies blue persistence; it does not
yet prescribe a cover with arbitrary target count.

Replay: python3 replay.py.
