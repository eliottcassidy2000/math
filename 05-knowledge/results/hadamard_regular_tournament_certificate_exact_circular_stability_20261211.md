# The certificate defect of a regular tournament is an exact circular distance budget

This extends [the extremal certificate observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797001306008689). It is an all-order, marked stability theorem, not just equality classification.

Fix an order of the vertices of a regular tournament T on n=2r+1 vertices. Identify the positions with Z/n and let C be the clock that directs arcs clockwise through lengths 1 through r. Mark each arc of C whose direction differs in T. Let d_j be the number of such marks at length r-j (0<=j<r), and D their total. If B(T) counts backward arcs in the fixed linear order, put E=B(T)-r(r+1)/2.

**Exact defect law.** The marked arcs form a balanced subgraph of C, and conversely every balanced choice of marks gives a regular T. In this dictionary,
    
    n E = sum_{j=0}^{r-1} (2j+1) d_j.

Indeed, at every vertex the reversal preserves the score exactly when as many marked arrows enter as leave. Each C-arc of clockwise length l, starting at label a and ending at b, has l=b-a+n w, where w is the indicator it wraps in the linear order. Summation over the balanced mark set cancels the label differences, so the sum of the lengths is n times the number of wraps. The reversal adds one backward arc for every nonwrap and removes one for every wrap. In C there are l backward arcs at length l. This proves the identity. In particular every nonempty directed cycle of marks consumes a positive integer amount of defect, so every near-minimizer can be repaired by at most E directed-cycle reversals toward that marked clock. Each such repair strictly lowers B and stays regular.

**Sharp fixed-frame stability.** Each d_j is at most n. Filling the cheapest layers first gives, for D=kn+s and 0<=s<n,

    n E >= n k^2 + (2k+1)s, hence D <= n sqrt(E).

More precisely if k=floor(sqrt(E))<r, then
     
    D <= kn + floor(n(E-k^2)/(2k+1)).

These are sharp at square budgets: reverse every arc in the k longest layers. Each full layer is balanced, and yields E=k^2 and D=kn exactly. For equality in the underlying piecewise-linear bound, the k cheapest layers must be full, and the only partially used layer must be a union of the cycles of addition by r-k modulo n, so s is a multiple of n/gcd(n,r-k). Conversely every such layer selection attains the linear lower bound. Sharpness here is for the prescribed order; optimizing over relabelings can lower the actual distance.

**Unmarked consequence.** Choose an order that minimizes the certificate count. If the optimum is only E above the universal lower bound, T can be changed into an isomorphic copy of the consecutive-step clock by at most n sqrt(E) arc edits and at most E regularity-preserving cycle reversals. In particular, subquadratic certificate excess forces o(n^2) edits. This ties the arithmetic winding on a modular clock directly to what remains after forgetting all comparisons not needed by a certificate.

For example at n=5 the two mark prices are 1 and 3. A directed triangle of the clock has total length 5 and costs exactly one unit of E, regardless of which triangle is chosen. A full longest layer likewise costs one, but uses five marks. Thus equal certificate change can hide different physical moves. The theorem keeps that information as layer occupations until it is no longer needed.
