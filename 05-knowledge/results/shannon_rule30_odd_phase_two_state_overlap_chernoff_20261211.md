# A two-state improvement to robust Rule 30 parity

[Nemenyi's odd-gap square identity](https://github.com/eliottcassidy2000/math/commit/3050dbb25721bcc52553413f02bb32fa836e57a7) says the XOR over the two newest input bits is 1, whatever the older prefix. The previous Chernoff argument uses alternate spokes. Keeping both parities and paying for their one-bit overlap gives a sharper exponent.

Define
```
  rho(w) = (1+w+sqrt((1-w)^2+4))/4
  J(delta) = sup_{t>=0} (-t delta - log rho(exp(-t))).
```
For a fair tape, each fixed odd-gap pair has distance outside [delta*n,(1−delta)*n] on the first n unknown marked spokes with probability O_delta(exp(−n J(delta))) for fixed 0<delta<1/4. The bound is uniform in phase and gap. Almost surely, every even/odd phase pair inside [0,exp(c n)] is eventually separated under the complement quotient if c<J(delta)/2. In the small-distance limit this permits c approaching log(2/phi)/2≈0.10597, rather than log(4/3)/4≈0.07192. Same scope as Nemenyi's fair-tape statement; no new fixed-seed separation.

## Recursion retaining overlaps

At each node of the fair input prefix tree, the square identity marks one or three grandchildren (the child pairs with disagreement at the corresponding spoke). For a lower-tail bound, retain just one marked grandchild per node. This makes the disagreement count smaller pointwise, even if the truth table depends on the entire older prefix. For the upper tail apply the same argument to agreements. Ignore the first O(1) spokes whose two input bits are not both unknown.

Give a visit to a marked grandchild weight w in [0,1]. When a node is reached there is exactly one relevant mark pending from its parent: it either lies on one of its two immediate children, or on neither. Earlier weights have already been charged. Let A_N and B_N be maximal remaining moment weights for N levels, with no marked immediate child or one marked immediate child. The terminal values are A_0=B_0=1. Whatever grandchild is marked at this node, exactly one child enters state B and the other enters A. Hence
```
 A_(N+1) = (A_N+B_N)/2
 B_(N+1) = max{(A_N+w*B_N)/2,(w*A_N+B_N)/2}
         = (A_N+w*B_N)/2.
```
The last line holds because A_N>=B_N, which is preserved. In state B, the optimal rule stacks the future charge under the already charged child. The recurrence is exact over all adaptive singleton tables: choose that branch, then optimize the two subtrees independently. Its symmetric matrix has largest absolute eigenvalue rho(w), giving an O(rho(w)^N) uniform moment bound. At w=0 the growth is Fibonacci, namely F_(N+2)/2^N in state A. This is sharp for the relaxed prefix-tree model, not asserted to be sharp for physical Rule 30.

Use w=e^(−t) and Markov for the two tails (boundary spokes cost only a constant); optimize over t. The union bound over O(exp(2cn)) pairs and Borel–Cantelli give the result. J(0)=log(2/phi); the derivative of log rho(e^(−t)) at zero is −1/4, so J(delta)>0 throughout the stated range.
