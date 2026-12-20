# Multiple omitted ports: exact one-page book toll

In the #600/#1033 shared-class tripartite host, keep B×C complete, with |A|=a, |B|=b, |C|=c. Each A vertex chooses s distinct B neighbors and omits exactly r of C, where 1≤s≤b and 1≤r<c. Put d=as/b, e=dr/c and L=d−e. Assume d,e are integers. Then the optimum largest book is

    max(s, c−r, L + 1_{s does not divide be}).

If every edge must lie in a triangle, the same formula holds unless L=1 and s does not divide be, in which case no full-coverage fill exists. In particular, whenever the side-port books are not already larger, the toll for a nondivisible omission column is exactly one page for **every** r, not just r dividing c. This extends the [single omitted port](https://github.com/eliottcassidy2000/math/blob/b589a5b6d99f769320ad4d6b4432219cf18f286e/research/heraclitus-erdos600-1033-complement-port-divisibility-toll.md); it does not settle either unrestricted problem.

**Necessity.** Let n_i be the number of A neighbors of B vertex i and e_ij the number of them omitting C vertex j. The B×C book has n_i−e_ij pages and row sum (c−r)n_i. Global average is L. Reaching L forces every B×C book equal to L, then n_i=d and e_ij=e. Each C vertex's omitted mass summed over B is a multiple of s because every omitting A vertex contributes exactly s, proving s|be. Side books are identically c−r and s. If L=1 and all B×C books are positive then they must all have size one, so the same divisibility is necessary for full coverage.

**Construction.** Set g=gcd(c,r), C'=c/g and R'=r/g, so d=C't and e=R't for some integer t. Use C' omission types on the cyclic C shore: type i takes the r consecutive sites starting at **ig**. Their spatial order is essential: each C vertex belongs to a consecutive cyclic block of R' types. Give type i exactly floor((i+1)a/C')−floor(i a/C') distinct A vertices. These counts extend periodically in i because a is integral. Thus for any cyclic block of R' types the total A count differs from R'a/C' by strictly less than one, including when the block crosses the end of the list. In order of type, hand each A vertex s successive cyclic positions of the B shore, continuing the cursor across types. This gives each B vertex exactly d neighbors.

For each C vertex, all A vertices that omit it occupy one cyclic block of consecutive A vertices. When translated into B incidences this is a single cyclic run whose length differs from b e = sR'a/C' by strictly less than s≤b. Across the join, use as=bd, a multiple of b, so the cyclic run continues without an incidence gap. It follows that the omission count at each B vertex is between e−1 and e+1. Therefore all B×C books are in [L−1,L+1], sufficient for full coverage when L≥2.

For a flat solution note that s|bd automatically and gcd(C',R')=1, so s|be iff s|bt. Then all types contain exactly bt/s A vertices and each type uses every B vertex exactly t times. In this case all B×C books are exactly L and hence positive for every allowed parameter. This proves both assertions.


## Simultaneous degree-sum optimum

The same graph also minimizes the maximum of the triangle degrees of individual vertices. The three shores attain their separate lower bounds simultaneously:
```
A: s(c−r)
B: (c−r)d
C: s(a−floor(ar/c)).
```
An A vertex belongs to s(c−r) triangles by construction. The B average is (c−r)d and the constructed rows are all equal. A C vertex's triangle degree is s times the number of A vertices not omitting it. The minimum omission count is at most floor(ar/c) by averaging; the cyclic block construction attains that exact minimum. Thus the optimum over the host is the maximum of the displayed three quantities, attained by the same fill that attains the optimum book cap. These are simultaneous finite-host optima, not the unrestricted degree-sum or threshold statements.

## Examples and check

• (a,b,c,s,r)=(30,5,8,2,2): the side books have sizes 6 and 2; L=9 cannot be attained, and cap 10 is attained.  
• Non-partition case: (a,b,c,s,r)=(30,5,8,2,6) has three adjacent omission types at every C vertex. Here R'=3, L=3 and s∤be. The exact cap is 4, not just the first construction's upper bound 6.

The exact integer construction was replayed at 53,125 parameter choices with 2≤b≤16, 3≤c≤15, 1≤t≤8 and L≥max(s,c−r,2): 44,913 flat and 8,212 with the one-page toll. This is a finite check of the construction, not a result for arbitrary graphs.

The original [weaker per-type rounding](https://github.com/eliottcassidy2000/math/blob/09f95f81fda621b295b61e7ace16c49e319e39f6/research/heraclitus-erdos600-1033-multiple-omission-flat-books.md) charged a loss per active type. Sorting the types spatially first makes each entire set of active types consecutive, so there is only one rounding error.
