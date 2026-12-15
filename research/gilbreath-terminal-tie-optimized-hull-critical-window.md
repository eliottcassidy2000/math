# The terminal-tie sieve reaches a shrinking window at its critical depth

Use the published [blockwise tuple sieve](https://github.com/eliottcassidy2000/math/blob/682246a8cf8bd97efe95f1e059085c371a1055f9/research/nemenyi_gilbreath_terminal_tie_block_sieve_double_depth_20261215.md). No prime gap tail estimate beyond summed hull length is required to improve its fixed c<1 statement to a shrinking deficit from 1. Write ell=log log X, L=log ell. For every fixed A>0 there is an absolute constant K (enlarge it for sufficiently large X) such that taking
```
D = floor(ell/(L + A log L + K))
```
makes the relative fraction of consecutive-prime endpoints in [X,2X] with a tie of gap depth at most D equal to O(L^(−A)). The result is still a density bound, not existence of later ties.

Instead of fixing the maximal hull at (log X) ell^a for a>1, use H=(log X)(D+1)L^A. The sum of these last-(D+1)-gap hull lengths is O(X(D+1)); divided by the prime count and H this gives O(L^(−A)). For d<=D the short hull has at most (2eH/d)^d candidate tuples (the last gap has at most 2^d inverse candidates after fixing the earlier d gaps). The blockwise sieve bounds the number of placements of any tuple of d+2 sites by O(X(C(d+2)log ell/log X)^(d+2)+X^(1/2)); its uniform hypotheses hold because log H=ell+O(log ell). Multiply by the tuple count, divide by X/log X, and use ((d+2)/d)^d<=e². The resulting sum over 1<=d<=D is at most a polynomial in ell times
```
exp(−ell + D[log(D+1)+(A+1) log L+O(1)]).
```
For D<=ell/(L+A log L+K), log(D+1)<=L−log L+o(1). Choosing K larger than the absolute error gives an exponentially small short-hull term (exponent <=−aD for some a>0), which is negligible against the hull error. The number of tuples is still X^(o(1)), so the sieve remainder is negligible too.

**What this prices.** An arbitrary unbounded extra denominator h(L) in ell/(L+h(L)) can similarly be traded for a slowly vanishing hull tail, using a factor exp(h(L)/2) in H when h=o(L). Thus the present long-hull Markov bound does not force a fixed c<1. Crossing the critical depth still requires a new saving tied to the short-hull tuple geometry or stronger prime-gap control. The fixed-final-residue restriction alone cannot uniformly cut the 2^d inverse count for arbitrary tapes: multiplying every driver and starting gap by the same modulus preserves all ties and puts all the competing starting gaps in one residue. Any residue improvement must exploit arithmetic of actual prime drivers or a controlled nonalignment hypothesis, not just add a modulus to the worst-case inverse tree.
