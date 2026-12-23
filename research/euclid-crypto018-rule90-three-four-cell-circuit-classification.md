# Complete three- and four-cell Rule90 spacetime relation classification (rotation 44/223)
Source 000018's heading and public Boolean arithmetic theme prompted independent Rule90 parity geometry. [Directory](https://github.com/anthropics/crypto-notes/tree/main/notes/000018-pke-from-three-xors). This is solely a classification of short linear relations in an infinite cellular automaton, not cryptography, inversion, or security analysis.

Under arbitrary initial bits over F₂, observation at time t and position j has Laurent-polynomial row w=x^(j−t)(1+x²)^t=x^a(1+x)^b, a=j−t, b=2t. A relation means the XOR vanishes for EVERY input. Shift min a and min b to zero, i.e. factor common unit/monomial. Classify any three/four distinct monomials x^a(1+x)^b with nonnegative normalized exponents. In the literal Rule90 lattice b is even; retain only those patterns with even b. No relation of two distinct observations.

## Three
At x=0 and x=1 the minimum exponent must occur an even number of times (leading coefficients in F₂ are all1). In a triple each occurs twice, and the two minimum pairs cannot coincide (duplicate monomial). Therefore normalized relation is 1+x^m+(1+x)^n=0. Degree forces m=n, and Pascal/Lucas gives m a power of2. Thus EXACTLY the dyadic Rule90 propagation triangles: two observations on one earlier row separated by 2^r and the midpoint 2^(r−1) rows later, r≥1. Not just sufficiency.

## Four: disjoint versus shared minima
The minimum for either exponent must occur twice or four times. Four times would make a polynomial with four distinct powers of one indeterminate, impossible. Both minimum pairs cannot coincide. They may share one site or be disjoint. No smaller relation within a qualifying quartet, since any triple relation plus a fourth nonzero term cannot vanish.

### Disjoint
Normalized relation x^a+x^b+(1+x)^c+(1+x)^d=0, 0<a<b, 0<c<d. Degree b=d. Valuations force a=2^v₂(d−c) and c=2^v₂(b−a). Write b−a=c m, d−c=a n with odd m,n. After factoring x^a(1+x)^c, equality is Q_m(x)^c=Q_n(x+1)^a, Q_m=(1+x^m)/(1+x).
If either Q is constant, both are, m=n=1 and b=d=a+c, with arbitrary powers of2 a,c.
Otherwise both Q are squarefree nonconstant, so equal root multiplicities force a=c, and degrees force m=n. Thus Q_m invariant under x→x+1. Its roots are μ_m minus1. In algebraic closure of F₂, H=μ_m∪{0} is then closed under adding1; multiplicative closure implies closure under addition, hence a finite field. Therefore m=2^k−1. Conversely such a field supplies translation invariance. Equivalently all disjoint cases are (a,c powers of2) b=d=a+c, or a=c a power of2 and b=d a strictly larger power of2. Both have direct identities by Frobenius.

### Shared
Normalize as 1+x^m+(1+x)^n+x^u(1+x)^v=0, all m,n,u,v positive. If m,n both even, the sum is square and valuations force u,v even; repeatedly take square roots, eventually at least one m,n odd. Up to swapping x and 1+x, complete primitive list:
- (m,n,u,v)=(3,3,1,1).
- m=1, n=1+2^k, u=2^k, v=1 (k≥0).
- m odd, n a power of2 with |m−n|=1, u=min(m,n), v=1.
All powers-of-two scalings of these work.

Proof: If m,n odd and both >1, differentiate. At x=0 the derivative x^(m−1)+(1+x)^(n−1) equals1, hence u=1; at x=1 likewise v=1. Degree now forces m=n and degree m−1=2, so m=n=3. If both odd with m=1<n, at x=1 derivative forces v=1 and degree u=n−1; dividing by 1+x gives 1+(1+x)^(n−1)=x^(n−1), exactly power of2 n−1. m=n=1 impossible.
If m odd and n even, derivative at1 forces v=1. Differentiate to get x^(m−1)=x^u when u even, x^(u−1) when u odd. In first case u=m−1, original equality reduces to (1+x)^n=1+x^(m−1), n=m−1 power of2. In second u=m, reduces to (1+x)^n=1+x^(m+1), n=m+1 power of2. This also covers m1,n2. All converse identities follow from Frobenius (or directly expand the exceptional 3,3 polynomial).

Literal Rule90 observations require even b; these patterns automatically require at least one scaling by2 of the primitive shared form; disjoint a,c then both even. All relations of weight≤4 lie on one left-edge parity (a mod2). More general same-parity multiset relations are not classified here.

## Exact exhaust and archive
Independent pair-XOR collision census for all 169 monomials with a,b in 0..12 gave 2988 distinct four-term relations (three partitions per support, {"shared":6456,"disjoint":2508} partition matches); all fit classification. Shift and scaling are physical spacetime moves, not arbitrary isomorphism relabeling.
[Pascal dyadic circuit/cocircuit bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-dyadic-circuits-and-cocircuits.md) works in finite terminal cyclic quotient; our full spacetime lattice has weight3 circuits, and weight4 exceptional 3,3 geometry.
[Rule90 tetrahedral spine shadows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-overlapping-tetrahedral-spine-shadows.md): a rooted Boolean board carries the named evolution; this supplies its exact short read-dependence support grammar.
[Rule90 marked triangle local height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-marked-triangle-exact-local-height.md): integral height after phase specialization is distinct from a binary circuit.
Peer [Rule30 higher-order right-certificate interference](https://github.com/eliottcassidy2000/math/commit/ccfe5a3ed507fec5e0306af134c1ba3abad825cc) studies nonlinear iid certificate events; our algebraic circuit classification is exact linear Rule90. No inference to stationary Rule30 prize or absolute integer Gilbreath.
