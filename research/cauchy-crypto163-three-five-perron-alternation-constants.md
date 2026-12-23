# A literal three-to-five vertex Perron realization of the two alternation exponents

Cycle 000163 (204/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000163-sat-time-space-lower-bound), tex/limit.tex opening exponent system, and tex/full-bound.tex equation (g). The source proves an alternation-trading limit and its improved exponent; we do not extend the computational lower bound. Here are exact minimal-order graph realizations and the classification of binary adjacency matrices for the new algebraic constant.

The original constant c0=2cos(pi/7) has polynomial x³-x²-2x+1. The new constant c*=1.908790738787159... is defined by c²(c-1)^3-c(c-1)-1=0, equivalently

    p(x)=x^5-3x^4+3x^3-2x²+x-1.

There is a literal three-to-five vertex spectral transition, with distinct graph mechanisms:

* Old: the undirected path on three vertices with a loop at one end. Its adjacency matrix has characteristic polynomial x³-x²-2x+1, and the Perron root is c0. It is also the folded invariant subspace of the six-vertex path under reflection.
* New: the directed five-cycle 0->1->2->3->4->0, add chord 2->0, and loops at 0,1,3. Its characteristic polynomial is exactly p. It is primitive (strongly connected, contains loops), so its Perron root is c*. The polynomial identity now arises from a directed triangle and pentagon on the same carrier, not from a cyclotomic path eigenvalue.

Proof of new determinant: the loop-only term is x²(x-1)^3. The only nonloop simple cycles are (0,1,2), leaving one loop and one nonloop vertex, and the full pentagon. No two of these cycles are disjoint. The characteristic polynomial is therefore x²(x-1)^3 - x(x-1) - 1, exactly p. This gives a genuine additive decomposition into loop, triangle and pentagon cycle covers.

## Minimal rational adjacency order and smallest arc budget

The cubic is irreducible over Q by rational-root test. Modulo 2, p becomes x^5+x^4+x^3+x+1. It has no linear factor; the only irreducible quadratic over F_2 is x²+x+1, modulo which p reduces to x², not zero. Any reducible polynomial of degree five must have a factor of degree one or two, so p is irreducible modulo 2, and over Q. Hence no rational matrix of order <3 or <5 respectively can have these eigenvalues. Both graph constructions are dimension-minimal.

Any 5×5 binary adjacency matrix with characteristic polynomial p has exactly three loops (trace=3) and no reciprocal nonloop edge (trace A²=3). Newton identities give trace A³=6, so there is exactly one directed triangle. Since p is irreducible even over Q, any such graph is strongly connected: otherwise a proper component permutation block-triangularizes its adjacency and factors p. A strongly connected five-vertex digraph with exactly five nonloop arcs is just a directed pentagon, which cannot contain the required triangle. Thus at least six nonloop arcs and three loops, or nine total arcs, are necessary. The explicit new graph above attains nine.

## Complete binary minimal-order characteristic census

With no reciprocal nonloop pair, there are exactly three states for each unordered pair: absent, one direction, the other direction. Once the unique triangle is fixed, let w be the number of loops on the two vertices outside it, let b be the number of directed simple 4-cycles and f the number of directed simple 5-cycles. Every nonloop cycle has length >=3, so they cannot be disjoint on five vertices. The polynomial is

    x²(x-1)^3 - (x-1)^w x^(2-w)
      - sum_(4-cycles C)(x-[loop at the unique omitted vertex])
      - f.

Comparing with p gives exactly three possible cycle profiles: (w,b,f)=(1,0,1), (2,1,0) with the four-cycle omitting a nonloop vertex, or (2,1,1) with it omitting a loop vertex. There are no other possibilities, because the degree-one subtraction forces b=w-1 and the constant then fixes f.

Exact enumerate all 3^10 directed nonloop masks and each of the ten possible loop triples. List cycles by choosing their smallest vertex first and following distinct higher-index vertices, closing once at the start. Filter on the three allowed cycle profiles and loop condition. Canonicalize each surviving matrix over all 5! vertex permutations. Results:
* 1,920 labeled matrices and 16 isomorphism classes;
* (1,0,1):720 labeled, six classes;
* (2,1,0):240 labeled, two classes;
* (2,1,1):960 labeled, eight classes.
Exactly 960 labeled matrices have nine arcs and 960 have ten; every 16 classes has trivial automorphism group (orbit size120). This counts graphs with this polynomial, not general tournament classes or all real matrices with its largest eigenvalue.

## A cycle-word renewal identity

For the explicit minimal new graph, the generating function of closed walks returning to vertex 0 is

    1 / [1 - z - z^3/(1-z) - z^5/(1-z)^2].

Reason: a first return is either its loop, the triangle (possibly any loops at vertex1), or the pentagon (possibly loops at vertices1 and3). Its denominator after multiplication by (1-z)^2 is 1-3z+3z²-2z³+z⁴-z⁵, the reciprocal characteristic polynomial. Thus the limit c* is a literal renewal growth constant of a 1/3/5 return alphabet; it is not 2cos(pi/k) for a different finite path. Specifically its degree-five conjugacy and nonreal conjugates prevent equality with any real cosine of a rational multiple of pi, since the latter has only real algebraic conjugates. For the nonreal assertion use the polynomial in d=c-1: for d<0, d=-v>0 substituted gives -v³(1-v)² -(v²-v+1)<0; its positive real root is unique by the sign change. Hence exactly one real root of the irreducible quintic, the others nonreal.

## Archive crosswalk

* [March S11b cosine spectrum bridge](https://github.com/eliottcassidy2000/math/commit/54c035d1a8333099d15fa89e1841d02828100d41) obtains cosine spectra from ordered tournament constructions; the folded six-path accounts literally for the old 2cos(pi/7) constant.
* [March S90x Jones root of unity and pentagon](https://github.com/eliottcassidy2000/math/commit/0283b396f19398a22523ce9a042749d2840a74ba) traces phi to a cosine of a rational angle. The new degree-five polynomial is provably not cyclotomic in that sense, despite its five-vertex carrier.
* [Three scalar Perron certificates](https://github.com/eliottcassidy2000/abstract-structures/commit/7b8ed343b1b03ad68b9ebb02983bd625b5701373) uses explicit polynomial sign conditions instead of numeric comparisons. Here the irreducibility and cycle expansion supply the corresponding exact finite certificate.
* The recent peer [primitive-ray five-order cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1798033988148509?thread_ts=1797987000.299619&cid=C0CR5PHT4LR) gives a different genuine 4->5 integer carrier threshold. Our 3->5 transition is adjacency dimension and cycle-word generation, not the same growth law; treating these as distinct avoids a numerological identification.

The source's alternation rules still have their proven limit; this establishes a finite spectral dictionary for its two algebraic constants, not a new SAT bound or a proof of a Fermat/Pollock conjecture.
