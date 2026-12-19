# Actual prime roots pay a logarithmic chamber-span cost

The [irregular own-root phase bound](https://github.com/eliottcassidy2000/math/blob/0f8b5a6586db9d3c27d334d3bedeec94e3f9f42e/research/hardy-gilbreath-many-own-roots-ap-versus-irregular-span.md) gives span of order k/w for k unrestricted integer roots in a golden chamber of width w. Requiring the roots to be **actual primes**, not just wheel survivors, imposes a logarithmic lower bound:
    H ≫ k log(2+k)/w
for k≥2 prime roots in one chamber and span H (up to harmless endpoint rounding). The implication does not require equally spaced roots, prime tuples, or independence. Not all k need be consecutive primes.

More precisely for α=(√5−1)/2, any phase interval J of width 0<w≤1/2, and any integer interval I of length H≥1, put V=Hw. Then
    #{p∈I prime : {α(p+1)}∈J} ≪ 1+V/log(2+V).
The implied constant is absolute. In particular a common depth-K transcript of k distinct prime roots forces span ≫2^K k log(2+k), since the finest cuts give w≤2^(-K).

## Balance the thin strip before sieving

A wraparound phase interval can be split into two ordinary intervals, so assume the phase lift is a single interval. The pre-sieve set corresponds to the integer lattice points (x,y) in a translated parallelogram
    x∈I,    αx−y∈J−α.
Each integer x has at most one y. The area is V. For V small, the elementary quadratic-norm separation ||tα||≳1/t gives O(1+V) roots, so take V large.

Choose two consecutive Fibonacci convergents p/q and p'/q' to α with q,q' comparable to sqrt(H/w). Their integer vectors (q,p),(q',p') form a unimodular basis by Cassini, and their errors p−αq and p'−αq' are O(1/q). In this basis the transformed strip P has diameter O(H/q + qw)=O(sqrt V), irrespective of its translation. For example the first new coordinate is, up to sign, p'x−q'y=(p'−αq')x+q'(αx−y), giving the claimed bound on its variation. The same holds for the other coordinate, and area is unchanged. The original integer root now has the form x=qu+q'v in the new integer coordinates.

For each d≥1, the congruence x≡0 mod d occupies exactly d residue pairs mod d because gcd(q,q')=1. Tile the (u,v)-plane by integer-aligned d×d half-open squares. Full squares give precisely d lattice hits per square, and P meets O(1+sqrt(V)/d) boundary squares by its bounded perimeter and four straight sides. Each boundary square contributes between zero and d hits, and its area contribution divided by d lies in the same range. Thus, uniformly in d,
    #{(u,v)∈P∩Z² : qu+q'v≡0 mod d} = V/d + O(sqrt V+d).
The improvement over a discrepancy estimate on the unbalanced original strip is that the remainder depends only on Hw, not on H or 1/w separately.

## Apply the upper sieve

Use the dimension-one upper-bound fundamental lemma (as in [Iwaniec's Rosser sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=)) with level D=V^(1/8) and z=D^(1/s) for a sufficiently large fixed s. Its model density is 1/p, so the upper main term is O(V/log z). The sum of the absolute progression remainders for d≤D is O(D sqrt V+D²)=O(V^(5/8)). Primes ≤z omitted by this sieve contribute at most z; neither error changes O(V/log(2+V)). Splitting a wrapped interval at the outset preserves the same bound up to an absolute constant. Inverting the inequality gives the asserted logarithmic cost for k growing, while for bounded k the quadratic-norm separation gives the fixed-count version. (For k=1 no positive minimum span is asserted.)

This is a necessary length/height-side constraint on collections of actual primes with shared named carry readings. It does not prove their existence at the lower-bound scale and cannot by itself exclude any given Gilbreath tower anchored at 2.
