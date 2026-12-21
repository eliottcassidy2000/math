# Every balanced Chan–Pak skew fiber is an explicit weighted cut spectrum

The [balanced C3 carrier](https://github.com/eliottcassidy2000/math/blob/ec60b9481ee9e0fff95b7e079815ba0c46c62d2a/research/chan-pak-balanced-carrier-skew-ferrers-exact-pair-tower.md) leaves free paired bits after its ternary skew register is read. Here is an exact description at **every skew, not just zero**: the residual p-statistic is the weighted cut size on a complete graph of the free indices, plus a fixed baseline. The smallest positive residual jump is the degree of the innermost free index. Every fiber yields consecutive pairs precisely when the outer pair is free (for k≥2); no one fiber yields three consecutive odd heights. This diagnoses where to look for overlapping Chan–Pak windows, not a proof that they overlap.

## Explicit weights

Write k for word length and b_i for bits from least significant i=0 to most significant i=k−1. Fix c_i=b_(k−1−i)−b_i for i<floor(k/2), which fixes the skew D=d−rev_k(d). A mirrored pair is free exactly when c_i=0, and at odd k the center is free. Use K(t)=2^(t−1)+[t=1] for positive integer t. Make one vertex for each free mirrored pair or center. For i<j two paired indices give edge
```
W(i,j) = K(j−i)+K(k−1−i−j).
```
For a paired i and the odd center j=r=(k−1)/2 use W(i,r)=K(r−i).

Let d₀ set every free bit to zero, keeping all locked bits. Let S be the free indices whose bit is one. Then, exactly,
```
p(d) = p(d₀) + Σ_(i in S, j outside S) W(i,j).
```
To derive it, use p(d)=Σ_(i<j)(1−b_i)b_j K(j−i) and replace each free bit by (1+s_i)/2. The involution complement-and-reverse keeps the locked pattern, preserves p, and negates all free spins simultaneously. Thus every linear coefficient vanishes. Each term between different free indices contributes −K/4 to the spin product, and flipping that product from +1 to −1 adds K/2. Two mirrored pairs have two distances of each kind above; an odd center has two equal distances. Terms within a mirrored pair are zero because the two bits agree. This proves the cut formula.

## The first gap measured from the bottom

For a fixed other vertex, the edge weight to a paired free index is nonincreasing as that index moves inward. If it is moving toward the fixed vertex, both distances in W decrease. If moving inward on the other side, its first distance increases by one and the second decreases by one, but the second exceeds the first by at least two before even one step is possible. The last assertion follows from the index bounds (indeed for two distinct paired positions 2j≤k−2). The increments of K are nondecreasing: K(1)=K(2)=2, then 4,8,16,…. So in either case W does not increase. Moving all the way to an odd center further decreases the weight, as the second distance alone is at least the new center distance. If the fixed vertex is the center, the claim is just monotonicity of K.

Let v be the innermost free vertex (if there are at least two). For any nonempty nonfull cut, say v is on shore A, choose u on the other shore B. Every edge from v to B is in the cut; each w∈A other than v supplies a different cut edge (u,w) of weight at least W(v,w). Hence the cut sums to at least deg_W(v), and isolating v attains equality. This gives the exact first positive jump in p at each skew. For example at k=8 and c=(0,−1,0,+1), p₀=14 and the only other p is 32. The consecutive-odd pair starts are 54 apart, independently of Y.

## Consequences for windows

The exact carrier is H=H₀+3uD+3p(d)+2b₀, with u=4Y+2. If the outer pair is free, complement-and-reverse switches b₀ and retains the cut size; every cut height therefore supplies a pair. If it is locked, all resulting H are the same mod 6 since p is always even. In the free case there are only two residues mod 6, so no fiber supplies three consecutive odd heights. When u≥2^k, distinct skew fibers cannot even bridge such a gap: p≤2^k−2 directly by bounding each term of the recursion p(2v)−p(v)=v+(v mod 2) at the current width, so the gap between two adjacent skew bands is at least 3u−3(2^k−2)−2≥4. This rules out long contiguous windows at that high-address scale. The low-address overlaps and combining different carriers are not ruled out.

Replay independently evaluated the binary recurrence at all 65,532 addresses of widths 2–15, grouped them into 6,558 skew patterns, and checked the cut value and the exact first positive jump in each. Connections: [balanced carrier recursion](https://github.com/eliottcassidy2000/math/blob/ec60b9481ee9e0fff95b7e079815ba0c46c62d2a/research/chan-pak-balanced-carrier-skew-ferrers-exact-pair-tower.md) gives the canonical quotient; [positive arc-cut extension](https://github.com/eliottcassidy2000/math/blob/e6e8e5001a62e399c9ce87b3ece95977e177c3ed/research/euclid-chan-pak-observation-tower-false-symmetry-and-cycle-cover-cuts.md) gives an independent physical cut in a vertex extension; [mixed two-port repair](https://github.com/eliottcassidy2000/math/blob/a51dcea831b471d86e56d97d6bb8eece18813668/research/cauchy-chan-pak-two-port-tower-exact-mixed-repair.md) similarly retains a mixed term that single-marker summaries cannot see.
