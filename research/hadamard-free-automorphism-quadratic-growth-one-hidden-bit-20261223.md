# The quadratic free-group rail has exactly one extra dyadic observation bit

Circular pass 28, 000190. Source boundary.tex displays the automorphism φ of the free group on v,w,y:
```
v -> v,   w -> vw,   y -> y^-1 w.
```
It reports quadratic growth. We give exact lengths, class-two coordinates, and the observation period. This does not solve membership or finite Aut-tower halting.

Define P_k=product_(j=0,...,k-1) v^(2j)w and Q_k=product_(j=0,...,k-1) v^(2j+1)w, written left to right in increasing j.
Since φ²(w)=v²w and φ²(y)=w^-1 y v w, induction gives
```
φ^(2k)(y)=P_k^-1 y Q_k,
φ^(2k+1)(y)=Q_k^-1 y^-1 P_(k+1).
```
There is no free cancellation across y, so |φ^m(y)|=(m²+m+2)/2 for all m>=0. Cyclic reduction cancels the common suffix of the two positive flanks. At m=2k>=2 their common suffix has length 2k-1 (last w, then 2k-2 v's). At m=2k+1 it has length 2k (including the empty case k=0). Thus for m>=1 the cyclically reduced conjugacy length is (m²-3m+6)/2. Quadratic growth survives arbitrary conjugation; not just an artifact of the chosen free basis.

Abelianization of the even iterates gives simply (v,w,y) exponents (k,0,1). The quadratic growth is invisible there. In the free class-two quotient use ordered coordinates
```
v^a w^b y^c [v,w]^d [v,y]^e [w,y]^f,
[x,z]=x^-1 z^-1 x z.
```
Then the exact six-coordinate even-iterate register is
```
(k,0,1, k(k+1)/2, -k², -k).
```
Proof: P_k has v count k(k-1), w count k and [v,w] exponent -2 sum_(j=0)^(k-1)j². Q_k has v count k², w count k and [v,w] exponent smaller by k(k-1)/2. Multiplication in normal order subtracts b*a' in the [v,w] coordinate, c*a' in [v,y], c*b' in [w,y]. Invert P_k and multiply y Q_k: the first commutator exponent is -k(k-1)/2+k², the next two are -k²,-k. QED.

For any M>=2, observe these named coordinates modulo M. The abelian read has exact period M as k varies. The class-two read has exact period M if M is odd and 2M if M is even. A period must already be divisible by M (first coordinate). The square and linear central coordinates contribute no further period. The triangle difference under k->k+M is Mk+M(M+1)/2, congruent to zero for odd M and M/2 for even M. Doubling M closes it. Thus only the triangular central coordinate reads the extra bit. This is a statement about modular observations of an integer sequence, not a claim that φ descends to an exponent-M quotient with all coordinates independently reduced, which can fail at 2.

Archive: ordinary Jordan clock survives canonical maps; neutral-wheel physical-time moments (binomial receipt); commutator motif decks versus named descent. Shannon's modular false-witness density gives a compatible warning: the hidden named central coordinate is not licensed by a mere linear endpoint read. Here it is exact for all even iterate lengths, with a finite modulus period and no assumption on a stochastic model.
