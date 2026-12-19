# An all-length certificate for the fixed-capacity binomial frontier

[Gauss's capacity-64 pair restrictions and capacity-128 triple](https://github.com/eliottcassidy2000/math/blob/987ca9f76f8aaa8be6a237e3e20a4c5a93863639/research/gauss-binomial-path-frontier-capacity-64-and-first-triples.md)
are examples of an exact monomial ideal. Fix a capacity, an allowed
interval of cuts, and the scoring primes. Collapse duplicate one-cut
valuation vectors, and let a_i be the distinct vectors. On an unweighted
corridor every multiset is attained, by sorting the cuts. The same
construction works for any fixed finite alphabet of nonnegative vectors.

Introduce x_i for cut types, y_j for slack in each prime, and map
x_i to z times the monomial t^(a_i), and y_j to t_j. Compute a Gröbner
basis of the kernel with an order comparing first the sum of the prime
exponents contributed by x (the y weights are zero); break ties by any
monomial order. A pure x monomial x^u belongs to the resulting initial
ideal iff either its valuation vector is strictly dominated at the same
length, or its representation is not the canonical least one in its
equal-vector fiber.

Indeed, the fiber of x^u contains exactly monomials x^v y^w with
sum(v)=sum(u) and A v + w=A u. If w is nonzero, the competing monomial
has strictly smaller weight because the x contribute less total
valuation. If w is zero, only the tie-break acts. A monomial belongs
to the initial ideal exactly when it is not least in its fiber:
subtract the least monomial for one direction; for the other, any
kernel polynomial has coefficients summing to zero within each fiber.
One can compute the kernel by eliminating z and t from the relations
x_i-z t^(a_i), y_j-t_j.

Let B be the pure-x minimal generators of this initial ideal. These
are an all-length certificate, and count each surviving valuation
vector once. If k is the number of cut types, the ordinary generating
function by path length is

    sum_{S subset B} (-1)^|S| t^deg(lcm S) / (1-t)^k ,

where the empty lcm has degree zero. This is inclusion–exclusion over
sets of multiples. Thus each fixed capacity and allowed cut alphabet
has an eventually polynomial Pareto count. When counting all surviving
multisets rather than distinct valuation vectors, leave equality cases
unpenalized instead; the strictly dominated multisets are still an
upward-closed set with a finite minimal antichain by Dickson's lemma.

The algorithm does not promise a small basis or a polynomial running
time in a variable capacity. Its purpose is to distinguish a finite
search cutoff from an actual all-length certificate. Pair rules are
quadratic generators; genuinely new triple restrictions cannot be
found by examining only quadratic generators.
