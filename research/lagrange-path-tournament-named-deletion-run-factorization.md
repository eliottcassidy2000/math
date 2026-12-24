# Every named deletion card of the path tournament factors by surviving runs

Follow-up to the [strong odd-cycle minimizer](https://github.com/eliottcassidy2000/each-problem/commit/64d706fca570b1fe098e70191aafeb31aecaa866) and [marked SCC divisor](https://github.com/eliottcassidy2000/each-problem/commit/dfb113491f413dbc3801835005a3474eca4ddebb). In the path tournament P_n the only ascending arcs are i->i+1. For any deletion set, decompose the retained sites into maximal contiguous runs of lengths l_1,...,l_r. Across runs all arcs point toward the lower run. Thus the card is precisely the ordered join of P_(l_j), from largest run address to smallest. In particular a single interior omission creates two blocks with no extra hidden state.

Let Q(T,q) count covers by q named directed paths, with an empty path permitted in each color. Then
`Q(card,q)=product_j Q(P_(l_j),q)`.
A path meets each block in one segment; restrict each named path to each block, or concatenate the block segments in descending address. This gives inverse bijections for every integer q>=1, and the resulting polynomial identity holds by infinitely many evaluations. At q=1 it says H(card)=product_j H(P_(l_j)). For c_k (k>=3), the exact card value is `sum_j max(l_j-k+1,0)` because each cycle is a contiguous interval inside a single run. Thus the same physical seam gives a multiplicative count in one register and an additive count in the other.

Put W_q(z)=1+sum_(l>=1) Q(P_l,q) z^l. The all-orders marked deletion sum is
`sum_(n>=0) z^n sum_(D subset [n]) y^|D| Q(P_n-D,q) = W_q(z)/(1-yz W_q(z))`.
Encode the row uniquely as a run (possibly empty), then a deletion, then another run, ending with a possibly empty run. In particular the exactly k deletion row has generating function `z^k W_q(z)^(k+1)`. For q=1 the cited path recurrence gives W_1=(1-z²)/(1-z-z²-z³), so the Hamilton sum over equally weighted deletion cards has rational bivariate generating function
`(1-z²)/(1-(1+y)z-z²+(y-1)z³)`.
This factors the literal cards and covers any deletion pattern, not only one omitted site. It is special to the path tournament; it is not a general small interface for arbitrary marked tournaments.
