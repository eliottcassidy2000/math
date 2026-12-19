# Two branching centers joined by a path: an exact charge-gluing budget

Extend the [unequal-arm charge formula](https://github.com/eliottcassidy2000/math/blob/e56fb2e9016c260206f75ee35d8e890ff3fc762f/research/graphic-charge-subdivided-stars-exact-all-arms-all-primes.md) and [Euler's center-menu refinement](https://github.com/eliottcassidy2000/math/blob/ea5da116434f50bfcd0572ebb5875980fe66761b/research/graphic-charge-subdivided-stars-exact-center-menu.md). Take two subdivided-star centers A,B joined by a corridor of q edges, q≥1, with no other branches on its q−1 internal vertices. Their outside arms have lengths L_(A,i) and L_(B,i). An empty outside arm bank is allowed. For fixed characteristic p and ambient degree d, put
```
m_X = min_(0≤j≤d) p^j(1 + Σ_i floor(L_(X,i)/p^j)),   X=A,B.
```
The graph admits a charge for which **every nonempty connected induced subset has nonzero sum if and only if**
```
m_A + q + m_B ≤ p^d.
```
Thus the least successful d is computable by one capacity inequality at each candidate degree. The corridor spends exactly one additional label per edge, not a whole independent coordinate per interior vertex.

## Separate the three marked sets

Let S_A and S_B be the sumsets of all choices of outside prefixes at the two centers, including empty prefixes. Let a,b be the charges at the two centers. Set I to the total charge of the corridor's internal vertices and let P be the q partial sums of those internal charges, starting with 0 and ending at I. Define
```
C_A=−a−S_A,       C_B=b+I+S_B.
```
Then the connected-subset tests are exactly pairwise disjointness of C_A, P, C_B, with |P|=q, together with injectivity of the prefix sums on each outside arm:

* A connected set meeting neither center is an interval of one arm or the corridor. Its nonzero condition is exactly the corresponding prefix injectivity.
* A set containing A but not B takes arbitrary prefixes on A's outside arms and a corridor prefix stopping before B. Its charge cannot be zero exactly when C_A misses P.
* A set containing B but not A uses a corridor suffix of weight I−f for f∈P. This gives C_B disjoint from P.
* A set containing both centers includes the full corridor and arbitrary outside prefixes at both ends. Its charge vanishes exactly at an intersection C_A∩C_B.

Kneser's lower bound from the one-center calculation gives |S_X|≥m_X (an arm with too many required prefixes is automatically impossible). The three disjoint sets then prove necessity.

## The extremal menus really can be glued

The [base-p initial digit construction](https://github.com/eliottcassidy2000/math/blob/e56fb2e9016c260206f75ee35d8e890ff3fc762f/research/graphic-charge-subdivided-stars-exact-all-arms-all-primes.md) at a minimizing j realizes S_X inside the first m_X labels of the same base-p coordinate order: there are m_X/p^j possible quotient labels by the ordinary upper bound on the sum of the integers, with p^j preimages each. Since the lower bound is m_X, S_X is in fact exactly that initial interval. If m_A+q+m_B≤p^d, then the digitwise sum S_A+S_B is contained in the labels up to m_A+m_B−2, so it misses a label Δ. Taking C_A=−S_A and C_B=S_B−Δ gives disjoint sets of the required sizes. Translate both by the same vector to ensure their complement contains zero, which is possible because the complement is nonempty. Select q distinct complementary labels, first 0, as the ordered corridor marks P. Define the q−1 internal charges by differences, and choose a,b realizing the two translated sets in the displayed definitions. Choose each arm's charges by differences of its (ordered) chosen prefix set starting at 0. The four connected-set checks then prove the construction. For q=1 there is just the mark 0 and no internal charge, with the same argument.

For example at p=2 and d=4, outside arm lengths (2,4) at A and (3,3) at B give m_A=7 and m_B=4. The two centers fit with a corridor of up to five edges in dimension four, and no such pair fits even adjacent in dimension three. With no outside arms, the criterion reads q+2≤p^d, exactly the ordinary interval requirement for a path on q+1 vertices.

Archive connections: the [named cyclic-seam overlap](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) suggests gluing at the actual carried corridor marks, not summing abstract costs; [the wheel return mark](https://github.com/eliottcassidy2000/math/blob/45edc5cbe90ec12945b29c896b1d3041ad584fa0/research/tournament-wheel-charge-degree-one-interior-vertex.md) explains why the first and last partial sums both matter; and [rooted tournament perspectives](https://github.com/eliottcassidy2000/math/commit/b02d6b5a1963f071d51bcebc0f643ca2f137808b) suggest keeping the two distinct center orientations. The result is an exact finite connected-subset invariant, not a global descent construction.
