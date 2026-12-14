# A logarithmic-read bound for the adaptive Paley Tate digit decoder

In the [ternary Legendre table](https://github.com/eliottcassidy2000/math/commit/ec1a04f0a705cf05b55454b4edeb9ec9d4b7b332), a query at a for hidden x in F_ℓ returns χ(x−a)∈{−1,0,1}. For ℓ≡3 mod 4 these are literally the incoming, named-diagonal and outgoing colors of the Paley tournament. Write A(ℓ) for the optimal adaptive worst-case number and R(ℓ) for the fixed one. Independently of ℓ,
```
ceil(log₂(ℓ+1))−1 ≤ A(ℓ) ≤ ceil(log₂ ℓ)+2.
```
Consequently the [exact j-digit product formula jA(ℓ)](https://github.com/eliottcassidy2000/abstract-structures/commit/cf5f61180b2271932322648ca4b3098a4081b160) has near-binary information cost per digit with an absolute additive constant. This does not claim the exact value of A(ℓ) in general or settle a global Tate height bound.

## One exact second moment balances an arbitrary reachable candidate set

If S has s candidates, put D(a)=Σ_(x∈S)χ(x−a). This is the difference between the two nonzero branch sizes, and the zero branch has at most one element. For distinct x,y,
```
Σ_a χ((x−a)(y−a)) = −1.
```
Indeed omit a=y, apply the bijection a↦(x−a)/(y−a) onto the field minus 1, and use that any nonzero square factor has character 1. The diagonal sum is ℓ−1. Thus Σ_a D(a)²=ℓs−s² exactly. There exists a query with |D(a)|≤sqrt(s−s²/ℓ)<sqrt(s), making either nonzero branch have at most (s+sqrt(s))/2 candidates. This is valid for every S, not only a full field or a set already cut out by several character signs.

Let t=sqrt(s). Then t_next≤(t+1/2)/sqrt(2). After ceil(log₂ℓ) queries its upper bound is less than 1+1/[2(sqrt(2)−1)], whose square is less than five. If s≤4, two more queries suffice: the exact variance gives integer imbalance at most one for 2≤s≤4, so for s≤4 the worst next branch has at most two, and the next branch after two has at most one. The lower bound comes from the tree structure. By depth d, at most 2^(d+1)−1 secrets can be named, since any zero branch immediately singles out one secret, leaving at most two recurring branches. The initial field has ℓ secrets. This uses the zero symbol literally rather than treating the query as an arbitrary ternary partition.

For reference, any fixed bank of r distinct columns distinguishes at most 2^r+r rows (r possible named diagonals plus the purely binary signatures). An independent uniformly chosen column fails to distinguish any fixed pair with probability (ℓ−3)/(2ℓ), by the same character sum. The pair union bound therefore gives a fixed bank of at most ceil(2 log₂ ℓ) columns. These fixed bounds do not identify R exactly. The adaptive upper bound is the added assertion and gives a direct greedy strategy without relying on a character sum of growing degree.
