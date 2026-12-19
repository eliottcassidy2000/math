# A necklace bound forces unbounded Rule 30 left-edge clocks

For Rules 30, 90, 150 and 210, no single finite period can account for all eventual columns measured from the moving left edge of a nonzero finite seed. More quantitatively, if a prefix of width W has eventual period dividing p, then

    W <= (1/p) sum_{d|p} phi(d) 4^(p/d) - 1.

In particular its eventual common period is at least (log_2(W+1))/2. This is a moving-frame theorem, not a result about the stationary center. The reset/toggle mechanism and the eventual dyadic periods for Rule 30 are documented in [Rowland, Local nested structure in Rule 30, §5](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf). The bound uses a different feature: left-permutivity makes a pair of periodic columns recover its exact position relative to the left edge.

## The backward map

In normalized coordinates write F(a,b,c)=a xor g(b,c), with g(0,0)=0, g(0,1)=1. These conditions and the truth table identify the four rules above. The negative columns of the normalized row are zero and column 0 is one. Each column receives a periodic forcing once the previous two have settled, and a period-p composition is a map on one bit. Such a map is constant, identity, or negation; accordingly each longer prefix settles to period p or 2p. Start with the constant first column.

On the eventual period-p cycle, view each whole time-column as a word of length p, and write S for cyclic time shift. From two successive columns b,c the predecessor pair is recovered exactly by

    P(b,c) = (S c xor g(b,c), b).

In the sequence of pairs (c_(j-1),c_j), applying P moves one position left. The pair at j=0 is (0,1), whose predecessor is (0,0); the latter is fixed. Thus the *exact* first hitting time of (0,0) under P is j+1, for every j in the prefix. For example, if some pair at j>0 were already zero then iterating left would incorrectly send the fixed point to (0,1).

The same hitting time is unchanged by rotating both words simultaneously in time, since the predecessor formula commutes with that rotation and the zero pair is fixed. Hence different spatial positions cannot share a rotation class of pairs. A pair of binary time-words is a single four-symbol word, so Burnside counting gives (1/p) sum_{d|p} phi(d) 4^(p/d) rotation classes. Exclude the zero pair, which is never a spatial position in a prefix starting at its leftmost one. The elementary bound W <=4^p-1 follows immediately.

This argument separates two notions of compression. Temporal phase may be quotiented away for this width bound, but a pair class still retains the exact spatial distance to the anchored edge. Nothing here gives a relation between different times at a fixed physical position.
