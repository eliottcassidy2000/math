# Which single Frobenius cycles can a normal-basis-blind rule select?

Use the [gcd-stratum classification](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) for coordinate rules on F_(q^D). A nonzero gcd stratum with quotient polynomial h|z^D−1 is a single Frobenius cycle exactly when z generates (F_q[z]/h)*. This criterion has a complete explicit classification:

- **q>2:** besides the zero singleton, an intrinsic single cycle has length q^j−1 dividing D, from a monic primitive irreducible of degree j. There is one extra option when q=p is an odd prime: length p(p−1) dividing D, from the square of a primitive linear factor. No trace-nonzero cycle of this kind can be selected without a basis: nonzero scalings move its trace.
- **q=2:** write the length as 2^a L with L odd. The only possibilities are a=0,1,2, and
```
     L = product_i (2^j_i−1),   j_i≥2 pairwise coprime,
```
with the complete cycle length dividing D. Each degree j_i picks a primitive irreducible factor. For a=0 the linear factor z−1 can be absent or have exponent one; a=1 requires its square, a=2 its cube. The empty product is allowed. The list of degrees is unique if it exists.

In the binary case the number of such basis-blind single cycles at a listed length is the product of φ(2^j_i−1)/j_i, doubled for odd lengths. Each choice is a different gcd stratum. Thus F_(2^5) has no selectable single five-cycle by this criterion, whereas F_(2^7) has four selectable seven-cycles, two of each trace. For any dyadic extension D≥4, **not even one trace-one Frobenius cycle** is selectable by a basis-blind coordinate rule: all trace-one sites already lie in the same gcd stratum, of size 2^(D−1).

## Reduce to unit order in each primary factor

For a monic irreducible f of degree j with nonzero root α, put r=ord(α). On the factor f^b the order of z is r p^ceil(log_p b), where q=p^u. Indeed z^r−1 has a simple zero at f (r is prime to p), and raising to p powers multiplies its valuation by p. The unit group there has size (q^j−1)p^(uj(b−1)). CRT therefore requires each α to be primitive, every pair of odd/tame factors q^j−1 to be coprime, and at most one primary factor to repeat (two nontrivial p-parts cannot combine into a single cyclic order of the product size). A repeating factor must satisfy uj(b−1)=ceil(log_p b). For b=2 this allows exactly u=j=1; b=3 works only for p=2, u=j=1; for b≥4 even the base-2 ceiling is smaller than b−1. For q>2 the tame factors all share q−1, so only one factor can be present. For q=2 their pairwise gcd is 2^gcd(j,j')−1. The only linear factor is z−1, giving all cases above and also proving sufficiency.

For uniqueness of the binary odd factorization, cancel common degrees in two candidate lists. The largest remaining degree j would have a primitive prime divisor of 2^j−1 by [Zsigmondy's theorem](https://zenodo.org/records/2131326), unless j=6. A primitive prime cannot divide any factor on the other side of smaller degree. In the degree-six exception, 2^6−1=3²·7; on the smaller side only degree two contributes a factor 3 among degrees that do not introduce another unmatched prime (degree four introduces 5 and degree five introduces 31). Degree two can appear only once, hence cannot supply 3². This also rules out the exception.

Finally for binary coordinates the trace equals the sum of the digits, i.e. evaluation at z=1 (the trace of a binary normal element is one). In a stratum with h=f/δ, this is one precisely when h contains the entire linear primary power (z−1)^(2^v₂(D)), so trace one is compatible with a single stratum cycle only for v₂(D)≤1. If D is dyadic then z−1 is the only irreducible; the unique trace-one stratum has size 2^(D−1), as claimed. The criterion is about fixed-coordinate rules under every normal-basis change. It does not prohibit a named basis or a construction using other field structure.
