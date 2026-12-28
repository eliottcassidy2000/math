# A single self-converse edge can have arbitrarily large center-deletion distortion

The [canonical center deletion map](https://github.com/eliottcassidy2000/each-problem/commit/d7896ab979a57705b44c42b2634af65f7aca70be) takes an odd self-converse tournament to an even self-converse class. There is no universal bound on the image distance of one edge. More precisely, for n=4k+1≥5 there are strong odd self-converse tournaments of order n(8n+1) differing by one arc whose even deletion cards have distance exactly n−2, ordinarily and after converse folding.

## Construction

Take indices in Z/n, put m=(n−1)/2, and let t=4n. There are three groups X, A, B. X has one vertex X_i per index, while A and B have transitive fibers A_i and B_i of size t. Inside each of A and B the quotient is the carousel (steps 1,...,m). All arcs between A and B point A→B. Join X to them by the rules
```
X_i→A_j iff i=j,         B_j→X_i iff i=j
```
with all contacts uniform to the indicated fiber. Inside X use the carousel on every difference other than ±1. For consecutive pairs write s_i=1 for X_i→X_(i+1). In T take s_i=1 exactly on the cyclic interval [-k,k−1]; in T' take the interval [-k,k]. This flips a single arc. Both tournaments are strong, since each large group is internally strong, A→B, and the specified contacts give paths B→X→A and attach every X_i.

The anti-involution of T sends X_i to X_(-i), exchanges A_i with B_(-i), and reverses their internal orders. For T' replace every index map by i→1−i. Away from the consecutive X edges, all rules are preserved as reversed arcs by inspection. On a consecutive edge the induced index map is i→−i−1 or i→−i respectively, and the relevant sign interval is invariant under that map. The fixed vertices are X_0 and X_y with y=(n+1)/2=2k+1. These compute the canonical image classes regardless of possible other reversing involutions.

## Upper bound

Translate all indices by y, preserving ranks inside the large fibers. This identifies the missing X site in the first card with the missing site in the second. No arc outside the consecutive X-edges changes. Pulled back by this translation, the positive sign interval of T' is [k,3k], exactly the complement of [-k,k−1]. Thus all n consecutive edges would disagree, of which two are incident to the deleted site; the cost is exactly n−2.

## Lower bound

Assume a relabeling of the cards incurs fewer than n−2 mismatches. It preserves the three groups: in either card a B vertex has outdegree at most (m+1)t, an X vertex has outdegree between nt and nt+n−2, and an A vertex has outdegree at least nt+mt+n−2. The gaps exceed the entire mismatch budget, which bounds every single degree change.

Delete both endpoints of all mismatched arcs from the compared orientations. This removes fewer than 2(n−2) sites in each card and gives an exact isomorphism on the remaining sites. In A each size-t fiber survives. The carousel is prime: if a module contains indices i and i+d with 1≤d≤m, the site i+m+1 distinguishes them and must also belong to the module. The pair i,i+m+1 at short separation m is distinguished by every remaining site, hence forces the whole quotient. Also each carousel outneighborhood has a unique source, its immediate successor, so every carousel automorphism is a rotation. In a nonempty inflation of this carousel, the maximal proper modules are exactly the original fibers: any module meeting several fibers projects to a module, and one meeting all fibers cannot omit a vertex because that vertex has both incoming and outgoing contacts to the other fibers. Thus the isomorphism of the good A sites rotates their indices by some lambda.

Now every X_i, including sites incident to mismatches, must map to X_(i+lambda). Otherwise its arcs to the more than t−2(n−2) surviving sites of A_i have the wrong sign, contradicting the budget. Since the two holes are X_0 and X_y, lambda=y. This forces all n−2 consecutive-X disagreements from the upper bound and is the required contradiction.

Each deletion card is self-converse, so allowing converse does not reduce its distance. Positive deletion distance also certifies that the original blue edge is not a loop. Direct checks for n=5,9,13 verified both reversing maps, the single changed edge, and the translating upper costs 3,7,11; the lower bound is the all-order argument above. The construction gives unbounded distortion, at least order square-root in ambient size along this family, not a sharp upper envelope.