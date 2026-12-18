# Exact generators for any number of marked conic views

Let C be a smooth plane conic over a field k, with r distinct k-rational marked points, r≥1. At each marked point use weights (1,2) on a coordinate along the tangent and its normal linear equation. Form the algebra of homogeneous plane forms carrying independent nonnegative order tags at these r points, with multiplication adding tags. This extends [the three original Witt views](https://github.com/eliottcassidy2000/math/blob/0d28f63a6622ebc9249d7dd17e7b622dd3636d78/research/witt-conic-marked-algebra-sharp-nineteen-generators.md); r other points are an abstract extension, not r new original Lean gates.

The exact minimal generator census is
```
degree one:  binom(r+3,2).
degree two:  3^r − [1 + 2r + 4 binom(r,2) + 4 binom(r,3) + binom(r,4)].
higher:      zero.
```
Thus r=3,4,5 need 19,52,175 generators respectively. The algebra is integrally closed by the same intersection-of-Gauss-valuations argument as [for three marks](https://github.com/eliottcassidy2000/math/blob/38c40ee27c9dbe9b00c3399363c6d9c07d049d6e/research/witt-conic-marked-normal-ring-with-parity-holes.md).

## Proof

The first-degree count is 3 unmarked coordinates, 2 choices at each singly marked point, and one chord for each pair of distinct points or tangent for each twice-marked point. Equivalently it is the dimension of the quadratic component on r+2 symbols: the two binary coordinates plus the r tagged marked linear factors. The ring restricted to the conic is the second Veronese of the polynomial ring on those r+2 symbols: a binary form with specified marks is exactly the product of its named linear factors times an arbitrary remaining binary form, and the mark variables keep the factors algebraically independent from the two unmarked coordinates. The vector-space structure keeps the names even when the underlying binary factors are linearly dependent.

To lift, pair the roots of a binary form over the algebraic closure into chords or tangents. Assign each requested mark to one of its copies and retain it on that line. This gives the span of the target over the closure, hence over k. The kernel consists of a multiple of the conic equation Q. Dividing by Q removes exactly two units of weighted order at every marked point; tag the factor Q by the componentwise minimum of two and the original profile. Induction on the plane degree therefore generates the algebra by marked lines and all tags on Q in {0,1,2}^r.

A tag on Q of total ≤4 is redundant. Place its marked copies among four roots of C, and take all unmarked copies to be distinct points away from the marks and from one another over the algebraic closure. The multiplicity patterns are now (2,2), (2,1,1), or (1,1,1,1). For each pattern there are two distinct chord/tangent pairings; their plane products are not proportional, but their conic restrictions are proportional. Their scaled difference is Q times a nonzero scalar, with exactly the required tags assigned to the factors. Span descent again gives the statement over k. If total tag >4, a pair of lines cannot generate that tagged degree-two component, since each line carries at most two marks. Every such copy of Q is indispensable, and no higher degree is needed. Counting the excluded profiles is the sum of coefficients of degrees 0 through 4 of (1+z+z²)^r, giving the bracket.

## Relation to pair comparisons

The conic restriction interprets the degree-one generators as unordered pairs from r+2 named sources, with repeats allowed. The basic relation replaces one pairing of four source occurrences by another. These two pairings are identical on the conic, but their lifts need not agree: they can differ by Q. The first genuinely new generators are precisely the marked profiles for which no two lines can carry enough marks to perform that switch. This separates pairwise encodability from a shared lift, rather than identifying them.
