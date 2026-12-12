# One exact quartic packet recovers a dyadic antipodal clock

Follow-up to the seminar's sharp cyclic-stack counts and the fixed-tag antipodal-transversal classification. Distinguish a count of arrangements from an invariant that can actually recover one. Background for Fourier decks: [Jaming–Kolountzakis](https://nyjm.albany.edu/j/2003/9-12.pdf).

Let (d) be a power of two. Divide the projected clock by 15 and encode its choice in each antipodal pair on Z/(2d) by a signed function s(j+d)=-s(j), s(j) in {+1,-1}. Translation includes the global sign flip. Set zeta=exp(2*pi*i/(2d)), P(X)=sum_{j=0}^{d-1}s(j)X^j and alpha=P(zeta). The ordinary Fourier coefficients at 1 and -3 are 2P(zeta) and 2P(zeta^(-3)). Thus Q=P(zeta)^3 P(zeta^(-3)) is a zero-sum four-frequency reading divided by 16. It is an exact element of Z[X]/(X^d+1), not one fixed-precision scalar.

**Theorem.** Q determines the entire clock up to translation. Therefore the unordered pair {Q, conjugate(Q)} determines it up to translation and reflection.

Proof. The minimal polynomial of zeta is X^d+1, so alpha is nonzero and its exact field value determines the signed half-word. Write tau(zeta)=zeta^(-3), which is a field automorphism. If alpha and beta give equal packets, then r=beta/alpha satisfies tau(r)=r^(-3). Let h be the finite order of tau. Iterating gives r=r^((-3)^h), so r is a root of unity. Every root of unity in Q(zeta) is a power of zeta: an odd prime factor ell in its order would put a primitive ell-th root in the field, increasing the degree of the compositum by ell-1, and larger 2-power order also increases degree. Hence r=zeta^k, which multiplies the Fourier coefficient by precisely a translation phase. Minimal-polynomial injectivity on half-words finishes. Reflection sends Q to its complex conjugate.

One recovery formula is the telescoping product of tau^j(Q) with exponents (-1)^j 3^(h-1-j) for j=0,...,h-1. This equals alpha^(3^h-(-1)^h); among roots in Q(zeta), those coming from signed half-words form exactly one translation orbit. This is a recognition and reconstruction statement, not a low-bit or fast numerical decoder.

**Three-point data cannot replace order four.** In 0/1 notation for the half-word, with 0 denoting +1, the two d=16 words are
```
0000000000101100
0000000100000110
```
Their common signed autocorrelation at lags 0 to 15 is (32,12,8,12,8,4,8,4,0,-4,-8,-4,-8,-12,-8,-12). Their cyclic positive-run length multisets are different, with longest signed runs 10 and 7 (the negative runs are antipodal copies). All signed odd correlations vanish by antipodal translation. For 0/1 selection indicators the triple deck is also fixed by the pair deck, by expansion of (1+s)/2. The constant coefficients of the reduced quartic packets are 64 and -80 respectively. Repeating each clock cell m=2^k times gives examples at every larger dyadic depth: the lag-mq+r correlation is (m-r) C(q)+r C(q+1), 0<=r<m, and the maximum run length scales by m. A direct enumeration of all normalized words at d=2,4,8 finds no dihedrally inequivalent pair-deck collision.

The general mechanism is exact: in a finite Galois field, a marked return alpha^a tau(alpha) with |a|>1 has fibers consisting of root-of-unity ratios satisfying tau(r)=r^(-a). The power-of-two chart identifies these ratios with literal translations, while the fourth-order return transports the phase instead of separately averaging it away. This is a finite gluing fixture, not an arithmetic positivity or absolute-shtuka theorem.
