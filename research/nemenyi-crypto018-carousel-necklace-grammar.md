# Recursive carousel and transitive-sum tournament atlas

Independent mathematics, circular pass 060 (directory 000018, manifest only; cryptographic source methods excluded).

Let C_a for odd a=2m+1>=3 orient i->j iff j-i mod a lies in [1,m]. Define T to be the class generated from singletons by ordered tournament sums and substitutions C_a(T_1,...,T_a), with arbitrary nonempty children from T. Count ordinary isomorphism classes, not labelled tournaments. Write T(x) for the ordinary generating function including the empty tournament and S(x) for the nonempty strongly connected members (singleton included).

**Theorem.** Set H(x)=T(x)-1. Then
```
S(x) = x + sum_{a odd >=3} (1/a) sum_{d|a} phi(d) H(x^d)^(a/d),
T(x) = 1/(1-S(x)).
```
These equations uniquely determine the coefficients recursively, and give a lower bound for A000568 at every size. There is no overcounting.

Proof. Each C_a is regular, and the in- and out-neighborhood of a vertex are transitive. A proper module M is entirely in one such neighborhood of an outside vertex. All vertices of M have the same outside outdegree, so M is regular internally. A nonempty regular transitive tournament is a singleton. Thus C_a is prime. The source of each out-neighborhood is i+1, so every automorphism preserves successor and is a rotation, including a=3.

For a substitution, let M be a proper module meeting multiple child blocks. Its projection to quotient vertices is a module, since every block outside the projection sees M uniformly. Primeness forces the projection to be all a vertices. But any outside vertex in a partly occupied block then sees other blocks in both directions (C_a has both in- and out-neighbors), contradiction. Hence every proper module is contained in a child and the maximal proper modules recover the child blocks. A substitution is strongly connected: quotient paths connect distinct blocks; a directed quotient cycle through any block connects every ordered pair of vertices within it using outside vertices. Conversely every ordered sum decomposes uniquely into ordered strongly connected components. Thus every non-singleton strong member has a unique carousel quotient and a cyclic tuple of ordinary child isomorphism classes, up to rotation. Burnside gives the necklace series, since a rotation with cycles of length d repeats each chosen child d times, and there are phi(d) such rotations. The ordered sequence of strong components gives T. No term at degree n uses H_n on the right for S_n, because a>=3 and all children nonempty.

**Exact census.** The coefficients of T from n=1 to 20 are
1, 1, 2, 4, 10, 27, 76, 223, 680, 2116, 6700, 21526, 69952, 229543, 759522, 2531132, 8487974, 28621099, 96982176, 330062972.
At n<=4 these already exhaust ordinary tournament classes. At size five the family has ten of twelve, so the gap is a real structural boundary rather than an enumeration error.

For reproducibility, start T[0]=1, S[0]=0. For n>=1 evaluate S[n] from the finite d|a, a<=n convolution above (H[0]=0); then T[n]=sum_{j=1}^n S[j]T[n-j]. Integer divisibility checked through n=40.

Archive bridges: marked binary matrix halves become cross-block rectangular constant arcs; Catalan tree popcount degree barrier suggests passing from fixed arity to all odd arities without sacrificing unique parsing; rooted-size-change gives the precise distinction between quotient reconstruction and deleting an arbitrary vertex. The simultaneous Ferrers refinement question concerns whether quotient ranks retain block coordinates: here the canonical module partition supplies those coordinates intrinsically. The formula is for a restricted recursive family, not a formula for all of A000568.
