# Transitive tournament maximizes every convex ranking-distance tariff

Circular pass 40, directory 000202. Source abstract only, independent tournament geometry, no list decoder or cryptographic construction.

For tournament T let B_T be its number of backward arcs under a uniformly random ordering of vertices. Let I_n be inversion count of a uniform permutation of n names, equivalently B for a transitive tournament. Then
```
B_T <=cx I_n: E φ(B_T) <= E φ(I_n)
```
for every convex real φ. Both variables have mean binom(n,2)/2. This strengthens a moment-generating comparison to every convex tariff.

Proof by induction. Choose the last vertex v uniformly. Its contribution is the outdegree d_v to remaining vertices; the residual order is uniform, so B_T conditional on v is d_v+B_(T-v). By the induction hypothesis replace that residual by an independent I_(n-1), increasing every convex tariff. Let g(d)=E φ(d+I_(n-1)), convex in d. The sorted score sequence is majorized by (0,1,...,n-1): the sum of any k outdegrees is at least binom(k,2), contributed by internal arcs, and the total equals binom(n,2). Hence the average g(d_v) is at most the average g(0),...,g(n-1) (elementary convex majorization, equivalently successively balancing pairs of scores). The final sum is E φ(I_n) since inversion count has independent insertion increments uniform on 0,...,n-1. QED.

**Exact strictness and cyclic deficit.** Let Z be the cyclic triangle count. A triple of vertices contributes three comparisons. For a transitive triple their total backward count has variance 11/12; for a directed triangle it is 1/4. Each individual comparison has variance 1/4, and two comparisons on disjoint pairs are independent. Summing the covariance contributions triple by triple,
```
Var(B_T) = n(n-1)(2n+5)/72 − 2Z/3.
```
So equality of all convex tariffs occurs iff Z=0, equivalently T is transitive. This is the exact structural cost of cyclic triangles in the ranking-distance distribution.

**Exponential generating and low radius bound.** Write P_T(z)=∑_orders z^(backward arcs). The insertion recursion plus convex order yields P_T(z)<[n]_z! for every 0<z<1 when T is nontransitive, where [n]_z!=prod_{i=1}^n(1+...+z^(i-1)). More quantitatively
```
P_T(z) <= [n-1]_z! * ([n]_z - z^(n-1)(ln z)^2 Z).
```
Indeed lower the function z^x by c x²/2 with c=z^(n-1)(ln z)²; it remains convex on [0,n-1]. Apply majorization to this corrected function. The square-score difference between transitive and T is 2Z because ∑ binom(d_v,2)=binom(n,3)-Z. This gives the stated bound on the sum over last vertices, and the recursion bounds the subproblem by [n-1]_z!.

The number of orderings of distance <=r is at most z^-r P_T(z), for 0<z<1; the same cyclic penalty thus improves the uniform Chernoff-style bound. We do not infer pointwise stochastic domination of cumulative histograms from convex order: the distributions have the same mean and are not identical. In a 3-cycle all six orders have <=2 backwards, whereas the transitive tournament has only five. Enumeration through six sites found transitive maximal for cumulative counts below half the total arc count, but this finite observation is not used or claimed as a theorem.

Archive: Chan–Pak mirror-cycle signed component factorization, balanced chord fibers and Hamilton gap, capped difference boundary summaries. The insertion recursion is one exact way to control ranking-list geometry while respecting the actual named scores; Shannon's score-parity modular distance law concerns a complementary orbit. This is not a general list-decoding theorem or a Chan–Pak proof.
