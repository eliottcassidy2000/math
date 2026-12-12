# The growing-motif gain is sharp for disjoint copies of a common shape

[Hadamard's growing-dilation construction](https://github.com/eliottcassidy2000/math/commit/c3916dee33b2dc1bfc3bdfa62ea2c3ef30f9e66f) packs k binary Gilbreath switches in span O(k log^6 k/(log log log k)^5). This is optimal, up to constants, among disjoint translates of **any common six-site motif**, even if the motif is redesigned for each k and is not a dilation. The theorem is about admissibility of the union of sites, as in that construction, not about occurrence in primes.

More generally, let D be a set of b distinct integer sites, b fixed and at least two, with diameter H. Suppose k translates have pairwise disjoint interval hulls and their union is admissible. If their enclosing span is N, then for large k,
`N >= c_b k (log k)^b / (log log log k)^(b-1)`.
The same order is a lower bound if a fixed finite number of common shapes are allowed, with an additional constant depending on the number of shapes. Different shapes per copy, overlaps, and admissibility imposed only on selected branches rather than on the whole union are not covered.

## The collision product pays for every small-prime discount

For each prime p choose a residue r_p missing from the union. Every center x therefore avoids the nu_p = |D mod p| residues r_p - D. The missing classes may be chosen arbitrarily and differently at each prime. Their positions do not affect the CRT error: for squarefree d the exact residue count is product_(p|d) nu_p <= b^omega(d), so the counting error for a translated center interval is no larger. Admissibility also guarantees nu_p < p.

Take sieve level T=N^(1/4) and z=N^epsilon with fixed epsilon>0 sufficiently small in terms of b. The [upper-bound fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) bounds the number of centers by
`O_b(N V(z) + N^(1/4)(log N)^(b-1))`,
where V(z)=product_(p<=z)(1-nu_p/p). Indeed nu_p<=b supplies a fixed uniform dimension bound, and the sum of b^omega(d) up to T is O_b(T(log T)^(b-1)), by comparison with the b-fold divisor function. This step does not require the shape to be fixed as N varies.

Put Delta=product_(u<v in D)(v-u). For a noncolliding prime p not dividing Delta the local factor has b distinct residues. At the other primes the largest possible factor is the one-residue factor 1-1/p. For p>2b, compare to the convergent-correction baseline (1-1/p)^b. At noncolliding primes the ratio is 1+O_b(p^-2); at collision primes it is at most (1-1/p)^(-(b-1)). All p<=2b can be absorbed into a constant depending only on b. Mertens therefore gives
`V(z) <<_b (log z)^(-b) * [product_(p|Delta) (1-1/p)^(-1)]^(b-1)`.

Uniformly in Delta, this last product is O(log log(10+Delta)). Split its primes at log(10+Delta): the small-prime product is bounded by Mertens; the tail contains O(log(10+Delta)/log log(10+Delta)) primes, with reciprocals at most 1/log(10+Delta), so contributes only an absolute bounded factor. Since Delta <= H^binom(b,2), the total gain over dimension b is at most O_b((log log(10+H))^(b-1)). This bound charges any pattern of coincidences, not only primes dividing a common dilation.

## Disjointness makes the saving only triple-logarithmic

If N >= k(log k)^b there is nothing to prove. Otherwise disjoint hulls give H <= N/k <= (log k)^b. The bound just obtained then gives
`k <<_b N (log k)^(-b)(log log log k)^(b-1) + N^(1/4)(log N)^(b-1)`.
Here log N is comparable to log k; the error is o(k) in the assumed range. Rearranging proves the claim. With B shapes, pass to at least k/B copies of one of them and repeat the argument for fixed B. The upper construction for b=6 quoted at the start supplies the matching order.

The two constraints now play separate roles. The integer difference kernel supplies a fixed number of invisible labels in a translated motif. On the arithmetic side each prime identifies some motif sites; all such identifications are supported on the prime divisors of a single collision product. Disjointness bounds the diameter, so even a redesigned motif cannot make that product large enough to buy more than the triple-logarithmic saving. To improve the span order one has to change the architecture beyond a fixed-size bank of disjoint common shapes.
