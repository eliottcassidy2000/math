# Tournament stabilizer branching with no fresh singleton

Circular mathematical pass 20, directory 000182. Pure finite permutation geometry inspired by the coherent-configuration no-matching condition; no factoring procedure or claim about GRH.

Let G act by automorphisms of a finite tournament, and let X be a nontrivial G-orbit. Define H_h to mean: for each ordered list W of fewer than h marked vertices of X and every nontrivial orbit Y of G_W on X, marking a member a of Y leaves no singleton in Y minus {a}. This condition restricts to any orbit of a stabilizer with remaining depth h-|W|. Define L_0=3, L_1=7, and
```
L_h = min(1+4 L_(h-1), max(1+2 L_(h-1),8 L_(h-2)-1)), h>=2.
```
Then |X| >= L_h. In particular the first bounds are 3,7,23,55,183,439,1463,3511,11703,28087,93623,224695. These are necessary bounds, not asserted attainable.

Proof. Every automorphism group of a tournament has odd order: an involutive permutation would exchange endpoints of some arc and reverse it. Cauchy's theorem now applies, so each orbit has odd size. A nontrivial one has at least three points. After marking one point a, the nontrivial suborbits occur in paired orbital types (converse directed pair orbitals have equal valencies). None is singleton under H_h. Every such suborbit has depth h-1, hence size at least L_(h-1). This proves L_1=7 and gives the bound 1+4L_(h-1) if at least four suborbits occur.

If there are exactly two, they are the out- and inneighbors of a and have equal size. The induced tournament is rank three under the action and is regular of size n. Any distinct pair has exactly t common outneighbors, independent of pair order, since G is transitive on ordered arcs. Counting pairs of incoming neighbors of each vertex gives t = (n-3)/4. For an arc a->b, the division of X minus {a,b} by its two adjacency signs to a,b has sizes t,t,t,t+1: subtract from the out- and indegrees (n-1)/2. Each cell is a union of G_(a,b)-orbits, all odd, and no singleton appears there by H_h when h>=2. Each constituent has at least L_(h-2). In particular the even member of t,t+1 must comprise at least two such orbits and is >=2L_(h-2). Thus t >=2L_(h-2)-1 and n>=8L_(h-2)-1, in addition to n>=1+2L_(h-1). This completes the induction.

The first new cutoff is 23 rather than the naïve 15: at orders 15 and 19 the even cross-cell size 4 cannot decompose into odd orbits >=3. The four cells are genuine named directed comparisons, not merely a binary tally. A group-independent coherent configuration need not have odd suborbit sizes; the improvement is for actual automorphism actions. The bound is a necessary depth restriction only; no classification of extremizers.

Archive transfer: cyclic Frobenius marks and projective seams (cyclic words versus named common frame), fixed fiber-sum lifting (orbitwise invariant sections), decimate-then-fill Frobenius fibers (each visible class forces its full orbit). In peer Euler's rooted matching-slack result the named partner likewise changes the budget; here it is the named pair of tournament roots that forces the even cell to split. This is an exact graph-theoretic strengthening of the ordinary binary branching estimate for this restricted geometry.
