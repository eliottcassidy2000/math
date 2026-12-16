# When odd-prime sign gauges exist in a Gilbreath cone

This makes explicit the sign limitation in [the two-strip rank law](littlewood-gilbreath-two-strip-rank-and-dyadic-xor-circuit.md). The earlier [signed transfer coefficient work](gilbreath_signed_pascal_first_missing_transfer_coefficients_20261214.md) keeps the signs in a marked cone; here the question is when a change of cell coordinates can remove all of them. The [marked terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) gives a complementary terminal geometry. Statements about actual primes below are finite, in the study of [iterated absolute differences](https://www-users.cse.umn.edu/~odlyzko/doc/complete.html).

## Exact criterion, with ties included

In a full triangular cone of depth t put σ(v)=+1 or −1 at every child so its absolute difference is σ(v)(right−left). At equal parents either sign is permitted. Ask for multiplication at each cell by a nonzero scalar to turn the **operators** in the cone into ordinary signed differences. This is stronger than finding an accidental identity for its current integer values.

Over any field of odd characteristic this is possible if and only if **every row of the cone is weakly monotone** (directions may vary by row). To prove necessity, divide the edge coefficients by the ordinary signed-difference edge coefficients. The corrected sign on either incoming edge of v is σ(v). In a diamond two paths between the same endpoints must have the same product for a scalar change of coordinates. Their quotient is the ratio of the two middle σ's. Every adjacent pair in a non-apex child row occurs as the middle of one diamond, so each such row must have a constant σ. The apex's single sign is automatically constant. This requires that the parent row's nonzero comparisons agree. For sufficiency, choose the signs at ties to agree with the rest of that row and gauge recursively by one sign multiplier per row. The construction also works over a ring of odd residue characteristic when the allowed scalar changes are units. A diamond quotient −1 cannot be repaired by allowing more invertible scalars, since a ratio around a closed loop is gauge invariant. Characteristic two is different: −1=+1 regardless of the cone. For example (1,4,2) already fails over every odd prime at depth two, despite having exact parity linearization.

## Pascal floor: exact optimum with arbitrary zero rows

Let m_d be the minimum entry at depth d in a flat cone. If its cap is H, necessarily
```
H ≥ sum_{d=0}^t binom(t,d) m_d.
```
More strongly, writing row d in increasing numerical order, its entry at index i starting from zero is at least Σ_j binom(i,j)m_(d+j) (omit unavailable indices). When one reads a monotone parent from its smaller endpoint, its successive positive or zero increments are the child entries in either forward or reverse order. The sum of its first i increments is at least the sum of the child's i smallest entries. Induction using Σ_(h<i) binom(h,j) = binom(i,j+1) gives the bound. Equality is attained simultaneously by setting row d to exactly that Pascal profile: take all rows increasing, so forward signed differences give the next prescribed row. In particular:

* With positive top values and without ties at any gate, every m_d≥1. Hence H≥2^t, and the top row (1,2,4,...,2^t) attains equality. A cap H excludes a fully strict flat cone deeper than floor(log₂ H).
* If only top positivity and a positive apex h are prescribed, the exact minimum cap is 1+h, achieved at **every depth** by (1,...,1,1+h). Thus simply ignoring ties gives a false depth bound. For named positive intermediate rows r the minimum cap additionally charges binom(t,r) per unit minimum, not one unit per row.

These are exact optimization statements on integer cones, not assertions about which examples are actual prime gaps.

## Replay on actual consecutive odd primes through 2,000,000

Use the half-gaps starting from 3, with depth counted after the half-gap row. For each depth and start test every subrow in the cone for both a positive and a negative adjacent comparison: either both are present (reject) or the row is weakly monotone (keep). The strict column additionally rejects every zero comparison. Sieve and compute actual absolute differences before reading comparisons.

| Depth | Weak flat | Weak flat, positive apex | Strict flat |
|---:|---:|---:|---:|
|1|148930|143497|143497|
|2|54118|45698|35671|
|3|8565|7317|1734|
|4|762|641|8|
|5|65|52|0|
|6|6|5|0|
|7|0|0|0|

Any deeper full flat cone would contain a flat depth-seven subcone, so there are none deeper inside this finite prefix. A witness at depth six starts at prime 752207 and has top half-gaps (22,6,5,4,3,2,1), with apex 15. No uniform prime-run inference follows. In particular the lack of flat cones does **not** exclude odd-divisible apices in nonflat cones; it shows why a proof relying only on globally unsigned strip ranks would miss nearly all real odd-prime chambers. The next test is to keep the nontrivial diamond quotients rather than discard those cones.
