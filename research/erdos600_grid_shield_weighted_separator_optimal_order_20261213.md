# Optimal-order coding cost of an exterior witness shield for a private-tip grid

Start with the [binary independent-set shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32) and [its grid atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/683fa01b3a7e0f6fb40e380dd7ba2774a0072ed8). The model is the bare h-by-b private-tip grid with h,b>=2. Cover all original nonedges by independent sets S. Each S can be turned into an exterior witness star with |S| private tips; price a set by its membership count |S|.

**The exact order of the minimum membership cost is**
```
Θ(hb [1 + log h/log(b+1) + log b/log(h+1)]).
```
In particular a square or comparably proportioned grid can be shielded at *linear* cost in its number of tips; the former binary coding overpaid a logarithm. Repeat each independent set k+2 times in the earlier star construction to force at least k deletions before any marked internal insertion at cap two. The lower bound here is in the independent-set membership model even for one coverage, not a lower bound against arbitrary one-page exterior hosts or for k-multiple coverage.

## Upper bound: use the correct alphabet on each shore

Include whole A, whole B and whole tip set for the three internal independent families. Encode the h row labels in base b+1, using d=ceil(log_(b+1) h) digits. For each position and symbol u, put all tips with row digit u together with the A-vertices whose row digit is different from u. This is independent: no selected A-vertex is the unique owner of the row of a selected tip. Every missing A–tip edge is separated by at least one digit. At a position each tip pays once and each A-vertex pays b times, for exactly 2hb memberships (count empty symbols if used). Similarly encode column labels in base h+1 to cover missing B–tip edges. The upper membership count is
```
h+b+hb + 2hb ceil(log_(b+1) h) + 2hb ceil(log_(h+1) b).
```

## Lower bound: block-weighted set-pair inequality

Index the star sets by a common alphabet of coordinates. Let X_i be the coordinates containing A-vertex i, and Y_ij those containing the private tip at (i,j). Then X_i∩Y_ij is empty and X_i∩Y_kj is nonempty for i≠k, since those marked missing pairs must be covered. Choose one arbitrary j_i for every row. The set-pair permutation inequality yields
```
Σ_i binom(|X_i|+|Y_i,j_i|, |X_i|)^(-1) <= 1.
```
For completeness, its i-th term is the probability that all elements of X_i precede all elements of Y_i,j_i in a random ordering of the star index set. Two such events cannot coincide: an index in X_i∩Y_k,j_k and an index in X_k∩Y_i,j_i would each have to precede the other.

Take s=b/(b+1) and λ=log(b+1)/b. The inverse binomial dominates s^x(1−s)^y for x=|X_i|, y=|Y_i,j_i|, just by the corresponding binomial probability being at most one. Also −log s<=λ and −log(1−s)=bλ, so it dominates exp(−λ(x+b y)). Jensen's inequality gives
`Σ_i (|X_i|+b |Y_i,j_i|) >= h log(h)/λ`.
Average the choices j_i uniformly: the left side becomes exactly the total A plus tip membership, giving at least hb log h/log(b+1). Interchanging rows and columns proves the other log term. Every tip must be in at least one set, yielding hb as an additional lower bound. Taking the maximum of these three terms is within an absolute factor three of their sum.

Thus the two-dimensional marked grid can be made insertion-resistant at near-linear cost under this particular star construction. The construction does not force such a shield in an Erdős #600 extremizer; it shows that the exterior witness issue need not be expensive enough to dismiss solely by a vertex count in a balanced grid.

## The shield itself provides a repair in its exterior

The obstruction to internal moves cannot produce a bounded-gap extremal sequence in this model. At each shield center w, pair the private tips of its distinct arms arbitrarily in a matching, and add one edge per pair. The two endpoints share exactly w (their shore endpoints are distinct, and each tip originally has degree two). Each tip is in at most one new edge, so no triangle has two new edges. The only old edges that gain a page are the two center-to-tip edges charged by a pair, and no such edge is charged twice. This gives a cap-two same-order gain of at least Σ_w floor(|S_w|/2), independent across centers, without touching the grid or deleting anything. The next obstruction for actual extremizers is therefore shared exterior support: a large witness count cannot be modeled by a supply of private degree-two tips.
