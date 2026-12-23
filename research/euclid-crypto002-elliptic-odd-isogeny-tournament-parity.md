# 002 — Odd isogenies transport elliptic Cayley tournament blocks by an exact parity norm

Source [000002 elliptic curve arithmetic overview](https://github.com/anthropics/crypto-notes/tree/main/notes/000002-fast-p521-p384), tree 1999c7e5890c1ab0efa8944629a17f9dc82c547d. The source studies short Weierstrass formulas and coordinate representations. This session uses only the geometry of elliptic functions and separable odd isogenies; no scalar multiplication, signature, implementation, key recovery or cryptographic optimization. The user’s elliptic curve ↔ tournament and mod-2 tiling themes motivate an exact independent theorem.

Three archive inputs: [elliptic-paley-parity-resolved-smith-carry.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/elliptic-paley-parity-resolved-smith-carry.md); [quintic-wheel-marked-elliptic-isogeny.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/quintic-wheel-marked-elliptic-isogeny.md); [elliptic-tournament-chebyshev-twist-transport.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/elliptic-tournament-chebyshev-twist-transport.md). Paley parity sectors retain reversal sign, the marked quintic correspondence distinguishes isogeny from coincident traces, and Chebyshev cubing needs a twist bit. Here the odd kernel produces a precise common parity/converse bit, not merely a trace coincidence.

## Theorem

Let E:y²=x³+a x+b be nonsingular over F_q of characteristic >3 with q≡3 mod4. Suppose E(F_q) has odd cardinality. Write χ for quadratic character and epsilon(P)=χ(y(P)) on nonidentity P, epsilon(O)=0. No rational nonzero 2-torsion implies no y=0 among finite rational points, and epsilon(-P)=-epsilon(P). Thus epsilon defines a Cayley tournament on the finite elliptic group, orient P→Q iff epsilon(Q-P)=+1. This is a translation-invariant regular tournament, not necessarily doubly regular.

Let H be any rational subgroup of odd order h, and π:E→E'=E/H the separable quotient isogeny, with short-Weierstrass target scaled so π^*(dx'/2y')=dx/2y. For P not in H,
 product_(T∈H) epsilon(P+T) = (-1)^((h-1)/2) epsilon'(π(P)).
Hence taking XOR of all orientation bits from a vertex to an entire different H-coset, OR taking parity of the h×h cross-block, gives exactly the induced Cayley tournament on π(E(F_q)), with arrows reversed iff h≡3 mod4. Each row of the cross-block gives the same bit; each column gives the same bit with its direction convention. This is an actual functorial parity quotient, not an assertion that all edge information factors through quotient, and certainly not a general equivalence between elliptic ranks and tournaments.

Proof: on a short Weierstrass genus-one curve, div(y) is the sum of the three nonidentity geometric 2-torsion points minus 3(O). Zeros are simple and the pole at O of order3 follows from local parameter t=-x/y. The quotient by an odd subgroup is bijective on geometric 2-torsion, and separable translation quotient has simple étale fibers. Consequently
 F(P)=product_(T∈H)y(P+T)
 and y'(π(P)) have the same divisor. Their ratio is a nonzero constant. In local parameters t'∘π=t+O(t²) by normalization of differential; both y,y' have leading -t^-3. At P=O the remaining factors contribute product_(T≠O)y(T); this determines constant C exactly. Pairing T and -T gives
 C=(-1)^((h-1)/2) product_(one per ± pair)y(T)^2,
 so χ(C)=(-1)^((h-1)/2). Apply χ to the equality. E' has no rational nonzero 2-torsion because π on 2-torsion is a Galois-equivariant bijection. The image group is odd; quotient difference is π(Q-P) and as Q runs over a fixed coset, differences run once over exactly (Q-P)+H, independent of the starting vertex in its own coset. So every row product equals the norm above. In the full h×h block each of the h differences occurs h times, hence its sign product is the row sign to the hth power, equal to row sign. Switching back from signs to bits counts negative arrows modulo 2. Under two successive normalized odd quotients the converse signs multiply exactly, since (-1)^((h1 h2-1)/2)=(-1)^((h1-1)/2+(h2-1)/2) for odd h1,h2. A nonnormalized target scale has to be retained as an explicit character factor, not silently ignored.

## Explicit cubic chart and replay

Over prime q≡7 mod12 take b a noncube square and E:y²=x³+b. There is no rational 2-torsion since x³=-b has no solution (-1 is a cube); H consists of O,(0,√b),(0,-√b), a subgroup of order3 (the horizontal tangent at x=0 has triple intersection, so the point is order3). Target E':y'²=x'³−27b and
 x'=(x³+4b)/x², y'=y(x³−8b)/x³
give the normalized degree-three map off H (the curve equation follows by expansion, differential scale from the pole at infinity). The theorem, or direct three-point norm, yields
 χ(y(P)y(P+T)y(P−T))=−χ(y'(π(P))).
Thus the three-cell parity exactly reverses the quotient arrow, a genuine 3→1 contrast. Example field p67 with b=4 has 57 points and quotient image19; p151 b2 has 171 points, quotient image57; these are arithmetic echoes of the degree57 and Ramanujan19 prior topics, not existence evidence.

Enumerated every rational point off H over primes 7,19,31,43,67,79,103,127,139,151,163,199 with b chosen first square noncube (ordinary textbook group law suffices for checks), verified target curve equation, every character norm, and that every nonzero image fiber has exactly three points:
```json
[
 {
  "p": 7,
  "b": 2,
  "N": 9,
  "h": 3,
  "image": 3,
  "nonzeroFibers": 2,
  "checks": 6
 },
 {
  "p": 19,
  "b": 4,
  "N": 21,
  "h": 3,
  "image": 7,
  "nonzeroFibers": 6,
  "checks": 18
 },
 {
  "p": 31,
  "b": 5,
  "N": 39,
  "h": 3,
  "image": 13,
  "nonzeroFibers": 12,
  "checks": 36
 },
 {
  "p": 43,
  "b": 6,
  "N": 39,
  "h": 3,
  "image": 13,
  "nonzeroFibers": 12,
  "checks": 36
 },
 {
  "p": 67,
  "b": 4,
  "N": 57,
  "h": 3,
  "image": 19,
  "nonzeroFibers": 18,
  "checks": 54
 },
 {
  "p": 79,
  "b": 2,
  "N": 63,
  "h": 3,
  "image": 21,
  "nonzeroFibers": 20,
  "checks": 60
 },
 {
  "p": 103,
  "b": 2,
  "N": 117,
  "h": 3,
  "image": 39,
  "nonzeroFibers": 38,
  "checks": 114
 },
 {
  "p": 127,
  "b": 9,
  "N": 147,
  "h": 3,
  "image": 49,
  "nonzeroFibers": 48,
  "checks": 144
 },
 {
  "p": 139,
  "b": 4,
  "N": 147,
  "h": 3,
  "image": 49,
  "nonzeroFibers": 48,
  "checks": 144
 },
 {
  "p": 151,
  "b": 2,
  "N": 171,
  "h": 3,
  "image": 57,
  "nonzeroFibers": 56,
  "checks": 168
 },
 {
  "p": 163,
  "b": 4,
  "N": 147,
  "h": 3,
  "image": 49,
  "nonzeroFibers": 48,
  "checks": 144
 },
 {
  "p": 199,
  "b": 2,
  "N": 189,
  "h": 3,
  "image": 63,
  "nonzeroFibers": 62,
  "checks": 186
 }
]
```
This is a local isogeny-and-parity statement at each finite field; it does not determine rational Mordell-Weil rank, global arithmetic descent, ordinary automorphism towers or Chan–Pak. Next 003.