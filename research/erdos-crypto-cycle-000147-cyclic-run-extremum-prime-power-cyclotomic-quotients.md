# 000147 — exact fixed-weight dyadic extremum and the prime-power cyclotomic quotient family

Cycle 214/223. Independent arithmetic. For a nonconstant periodic binary word of length L and weight w, session146 gave mean g=mean x(1−x) by its weighted cyclic mismatches. Here the full fixed-weight minimum is
G(L,w)= 4(1−2^(−w))(1−2^(−(L−w))) / [3 L (1−2^(−L))],
attained precisely by a single contiguous run of the w ones, up to rotation.

Proof. Write the cyclic gaps between ones as g_i≥1, sum g_i=L. Minimizing weighted mismatches is maximizing weighted directed pairs of ones. The part depending on the gaps is exactly Σ_(i,r=1..w−1)2^(−(g_i+...+g_(i+r−1))) (the remaining lag multiples of L are constant). It is convex on the gap simplex, strictly convex if w≥2 by the r1 terms. A convex function achieves its maximum at a vertex, and all vertices are cyclic shifts of the configuration with one gap L−w+1 and other gaps1. Strict convexity excludes nonvertices; w1 immediate. A contiguous block's mismatch number at lag h, 1≤h<L, is 2 min(h,L−h,w,L−w). Sum by horizontal layers: Σ_(h=1..L−1)2^(−h) min(h,L−h,w,L−w)=2(1−2^(−w))(1−2^(−(L−w))). Substitution into 146 proves the formula.

In particular among all nonconstant primitive L-words, one isolated 1 or 0 gives the smallest mean g (max uniform-arity density). If 2≤w≤L−2 the smallest mean g is the adjacent two-one/two-zero block, since the displayed expression strictly increases with min(w,L−w) up to the middle. This is exact and holds for every L≥4, not just a finite binary search.

## Prime-denominator equality cases
For the actual binary period of 1/p, L=ord_p(2), the period integer B=(2^L−1)/p is odd, and B≤(2^L−1)/3. If the circular word has one contiguous one-run, it must end at the least significant bit and cannot wrap around to the largest bit (that would give B≥2^(L−1)). Hence B=2^w−1 and
p=(2^L−1)/(2^w−1).
Divisibility of binary repunits gives w|L. If L/w is composite the geometric sum factors into two integers >1, so L/w=r prime. If w has a prime factor q≠r, put x=2^(w/q); Φ_r(x) divides Φ_r(x^q) because x^r≡1 and q permutes r-th powers modulo Φ_r(x), and the latter is strictly larger. More formally the polynomial divisor follows by evaluation on primitive r-th roots. This contradicts p prime. Therefore w=r^a, L=r^(a+1) for a≥0. Conversely, every prime p=Φ_(r^(a+1))(2) has ord_p(2)=r^(a+1), since p>2^w−1 and every proper divisor of L≤w. Its binary word is exactly the contiguous block and realizes equality.

The familiar Mersenne and Fermat primes are the a=0 and r=2 shores of THIS complete extremal family. It includes e.g. r3,a1: p=73, binary word 000000111 of length9 and weight3. No claim of infinitude or finiteness of any such primes is made. The theorem unifies their exact modular capacity property, not their primality.

Roots:
* [Hardy fixed-run repunit carry variance](./hardy-repunit-carry-variance-fixed-runs-and-sharp-second-gap.md): strict gap convexity on actual circular distances.
* [Mersenne cyclotomic OCF](../04-computation/mersenne_cyclotomic_ocf.py): the prime-power cyclotomic ratio explicitly appears in the historical archive.
* [Chan-Pak binary collapse of triangle blocks](./chan-pak-binary-collapse-of-triangle-blocks.md): the short-run address retains a separate quotient register.
* Heraclitus's adjacent-edit gap product sharp loss supplies the peer convexity mechanism; here equality gives a complete one-run arithmetic classification.

This is an exact extremal bridge from binary cyclic geometry to cyclotomic primality, not an Andrica or Fermat finiteness proof.
