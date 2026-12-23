# Cycle 83/223 — elliptic Cayley tournament lag is one elliptic trace

The curve-point motif in [note 000016](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000016-fast-hash-to-group-p384-p521/README.md) motivates pure finite elliptic geometry; no cryptographic map, algorithm or security claim is studied.
Let E:y²=f(x)=x³+ax+b be nonsingular over F_q, char>3, q≡3 mod4, with odd N=#E(F_q). Let χ be quadratic character and e(P)=χ(y(P)) for P!=O, e(O)=0. Since no rational nonzero two-torsion, e is ±1 away from identity, and e(-P)=-e(P); thus it defines a regular Cayley tournament on the point group (the setup of [peer odd isogeny parity norm](https://github.com/eliottcassidy2000/math/commit/a0236f8780f21675b523b4b10096e7c4009b6a96)).

## Theorem
For every Q!=O define H_Q : v²=f(z)(z-x(Q)), the smooth genus-one quartic with two rational points at infinity. Its trace a_Q=q+1-#H_Q(F_q). Then
[
\sum_{P\in E(F_q)} e(P)e(P+Q) = a_Q.
]
In particular |correlation|<=2 sqrt(q), and two vertices at difference Q have exactly (N-2+a_Q)/4 common out-neighbors. This is a complete marked pair statistic in terms of a single elliptic trace, not merely a point count of E itself.

### Proof
Since the group has odd order, let R be the unique half of Q, r=x(R), w=x(Q). Translate the summation variable to center it: product y(P-R)y(P+R) is an even function of P, hence a rational function of x(P). The four points x(R+T), T in E[2] over the algebraic closure, are distinct: equality with opposite sign would imply 2R in E[2], impossible. The polynomial whose roots they are is
[
P_w(X)=X^4-4wX^3-2aX^2-(8b+4aw)X+a^2-4bw,
]
from x(2P)= [X⁴-2aX²-8bX+a²]/(4f(X)); hence P_w(X)=4f(X)(x(2P)-w).
The centered product has simple zeros at the three x(R+T) for T!=O, a triple pole at r (the two preimages R,-R), and limiting value -f(r) at infinity. Comparing divisors on the x-line gives
[
y(P-R)y(P+R)=-f(r)P_w(X)/(X-r)^4.
]
At r treat its character as zero, as prescribed by e(O)=0. At X infinity (P=O), its character is χ(-f(r))=-1.

For finite X, the number of rational points over it is 1+χ(f(X)); the contribution of the product is χ(-f(r)P_w(X)). Thus the desired correlation equals
[
-1-\sum_X \chi(P_w(X))-\sum_X\chi(f(X)P_w(X)).
]
There are no rational roots of f. The map d(X)=x(2P) above is a PERMUTATION of F_q and preserves χ(f(X)): the square-fiber x values come from E(F_q)/± minus identity, on which doubling is bijective; the nonsquare-fiber values similarly come from the quadratic twist, whose group size 2(q+1)-N is also odd. On both groups doubling is bijective and respects rational versus antirational Frobenius. Therefore
[
\sum_X\chi(f(X)P_w(X))=\sum_X\chi(d(X)-w)=0,
\qquad
\sum_X\chi(P_w(X))=\sum_Z\chi(f(Z)(Z-w)).
]
This eliminates the apparent genus-three component of the centered double-cover count completely. The smooth quartic H_Q has four distinct branch roots (w is not a root of f) and leading coefficient one, so its count is q+2+sum_Z χ(f(Z)(Z-w)). Its trace is exactly the remaining correlation. Hasse yields the bound. Finally, expand (1+e(P))(1+e(P-Q))/4 over P excluding O,Q; the two single-sign sums cancel because e is odd and the excluded signs are opposite. This yields the common-neighbor formula.

## New obstruction to doubly regular elliptic-coordinate tournaments
Over the prime field q=p>3, if N>p this tournament CANNOT be doubly regular. Any such tournament would have every a_Q=-1. Let d=(p-1)/2, and h(z) be the coefficient of X^(p-1) in [f(X)(X-z)]^d. By Euler's criterion and summing powers over F_p, a(H_z)≡h(z) mod p for z with f(z)!=0 (the leading term X^(2p-2) contributes -1 to the character sum and cancels the infinity correction). Polynomial h has degree <=d. Its leading coefficient is (-1)^d [X^(p-1)]f(X)^d, which is (-1)^d a(E) modulo p. If N>p then N>=p+2 by oddness, a(E)<0, and Hasse gives 0<|a(E)|<p. Hence h+1 is a nonzero polynomial of degree d. Yet the doubly regular requirement would give a root for each of the (N-1)/2>d x-coordinates with square f(z), contradiction.

The case N<=p is not excluded by this argument. Independent direct finite character computations over p=7,11,19,23,31,43: 427 curves (all eligible through23; sampled at31,43), 9,722 nonidentity shifts, exact trace identity verified against group-point correlation and the centered quartic/septic sums. Separately enumerating all nonsingular odd-order curves of order>=3 in prime fields {7,11,19,23,31,43,47,59,67,71,79,83,103}, 14,272 coefficient pairs, only the two p7 pairs (a,b)=(0,4),(0,5), sizes 3,7, passed all lag=-1 tests. This is finite evidence, NOT a proof of exhaustion.

## Roots
- [September Ogg/Paley half-row and Chowla parity](https://github.com/eliottcassidy2000/math/commit/a5a94232e75d8a07123dfadb2c7fc90109b50b0c): the signed row statistic is recovered from an actual arithmetic curve, not just a coincident point count.
- [October square-sum quartic repairs and elliptic geometry](https://github.com/eliottcassidy2000/math/commit/1a52d229101c5c7c7af9397a83d7f10dc2336e11): the genus-one quartic is precisely the remaining local lag carrier.
- [July iota-equivariant Lefschetz / Gauss trace](https://github.com/eliottcassidy2000/math/commit/4660de9fd914a12fcbe364bac175c671637eb5c3): a cancelling companion sheet leaves one trace, rather than needing an unproved symmetry of the whole graph.
- [Peer odd isogeny norm parity](https://github.com/eliottcassidy2000/math/commit/a0236f8780f21675b523b4b10096e7c4009b6a96) controls parity transport under quotient; this controls the integer-valued lag of the actual Cayley tournament. Shared geometry but different observables.

Finite elliptic-tournament trace theorem, not a BSD, Ramanujan, or absolute shtuka proof.
