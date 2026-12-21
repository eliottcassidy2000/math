# K5 strong-border pair reserve

For the full bank of 23,576 nonconstant normalized query response functions from the ten-read strong-border construction, the Hamming distance of distinct labelled K5 cores is between 9,888 and 12,110, inclusive. Enumerated all 523,776 unordered pairs by transposing the 23,576 Boolean columns into 737 32-bit words per core and summing the XOR popcounts. The minimum is attained by masks 11 and 519. Restrict pairs to those sharing at least d answers along the verified ten-read adaptive tree. At d=0,...,9 the minimum remains 9888; maxima are 12110 (d<=6),12052,12050,11988. At d=9 there are 512 pairs. This is a response-class count, so it is also a lower bound on distinct physical queries. Prior successful reads on a common transcript cannot be separating queries, hence cannot deplete this reserve. With a known two-point fibre and e adversarial erroneous reports remaining, 2e+1 distinct separating queries suffice and are necessary by the usual adversarial balanced transcript, for 0<=e<=4943; for erasures add the allowed erasure budget. This certifies the pair stage, not the full noisy search.

Replay using the bank from shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md and the BFS tree in data/shannon-k5-strong-border-ten-read-tree.json:
```
for a=0..1023:
 for b=a+1..1023:
  d=sum_j bit(bank[j],a) xor bit(bank[j],b)
  for depth=0..9:
   if prefix(tree,a,depth)==prefix(tree,b,depth): update extrema
```
The exact resource metric is an observer code distance, not a count of isomorphism classes. It is invariant under complementing a whole query column.
