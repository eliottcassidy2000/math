# Petersen torsion beyond unique decoding: exact two-error lists and block weights

The [named deletion code](https://github.com/eliottcassidy2000/math/blob/1a66224798a77d404a03aa6f2dd6b0f27d4240f3/research/gauss-nine-clock-petersen-torsion-deletion-code.md) over F_p, p≥5, has n=p+1 labeled reports and block distance four. The [triangle syndrome decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/580d38fbc17f37faa8ec561c0add22b64416f84d/marked-torsion-deletion/triangle-syndrome-one-error-one-erasure.md) gives uniqueness at one error and one erasure. With **two wrong labeled reports** (no erasures), the exact maximum list size is three at p=5 and two at every p≥7. The extra list member at 5 comes from a genuinely projective row cancellation.

## The two-error list

Two distinct codewords within two wrong reports of the received word have distance four, so their respective error supports are disjoint pairs and their difference is a minimum word. A minimum word, after subtracting the unique common row constant, lives on the tetrahedron given by the union of the two error pairs. Its three opposite-edge weights are a,b,c with a+b+c=0. In particular each row sees at least two nonzero edges there, since at most one of a,b,c can vanish.

If there are three candidate codewords, choose the first as zero by translation, with error pair E, and call the other two error pairs F,F'. They are pairwise disjoint. The corresponding nonzero words D,D' are supported on E∪F and E∪F', respectively, in their normalized edge representatives. On each label e∈E the two rows must report the same received class modulo constants. For p≥7 there is an outside label not in E∪F∪F', giving a common zero entry, so those normalized rows actually agree. But then they vanish on both F and F', and each row has at most one nonzero entry, to its partner in E. Contradiction. Two candidates are attainable: choose any minimum word and let the received reports agree with it on two of its four labels and with zero elsewhere.

At p=5 the six labels are exhausted. On a row e∈E, D−D' is constant, say t, which forces both edges of D from e to F to have weight t, and both edges of D' from e to F' weight −t. The opposite-edge constraints on the tetrahedra then force the same t at the other endpoint in E; the E-edge weights in D,D' are −2t and 2t, respectively. Their difference −4t equals t exactly in F5, as required. Conversely for any partition E|F|F' of the labels into pairs and any nonzero t, these assignments define two minimum words with identical reports on E. Use that common report on E and zero elsewhere: zero and the two words are at distance two from it, with error pairs E,F,F'. A fourth candidate is impossible by disjointness of error pairs. The construction exhausts the three-candidate case up to translating by a codeword.

## Exact counts of ambiguous words

Let |C| be the code size, and A4=binom(n,4)(p²−1) the number of minimum words. Each unordered pair of codewords at distance four yields binom(4,2)=6 received words at distance two from both. Hence the total pair-incidence count is 3|C| A4.

At p≥7 this is already the count of ambiguous received words, all with list size two. At p=5 there are exactly 60|C| received words with list size three. To count, choose the baseline codeword, one of 15 pair partitions, its baseline error pair in 3 ways, a canonical ordering for the other pairs, and one of 4 nonzero t; each received word is counted three times for its three possible baselines. Since A4=360, this leaves 900|C| list-size-two words and 60|C| list-size-three words. Here |C|=5^8. This budget counts possible received arrays, not a claimed error probability for any model of noise.

## Complete block weights and higher-dimensional support

For a specified support of r<n labels, the shortened code has dimension f(r)=max(0,binom(r,2)−r), by the zero-star argument: subtract the common constant on the complementary rows and keep the zero-sum weights on their internal edges. Put f(n)=K=binom(n,2)−n−1, the dimension of the full code. By Boolean inclusion-exclusion, the number of words with *exactly* a specified r-label support is
```
                  sum_{j=0}^r (−1)^(r−j) binom(r,j) p^f(j).
```
Multiply by binom(n,r) for the block weight enumerator. For p=5 the nonzero counts at weights 4,5,6 are 360,18024,372240. The j-th generalized block weight is the least r with f(r)≥j; every support of that size is equally good. A subspace cannot be made to vanish on an extra named report merely by choosing an unusual tetrahedron.

The dual constraints supported on r named reports have dimension r(n−3)−K+f(n−r): the local row dimension is n−3 and the image rank is K−f(n−r). For 1≤r≤n−3 this simplifies to binom(r−1,2), supplied exactly by the triangles through one fixed anchor among the r labels. At r=n−2 and r=n−1 it is one larger (the residual row-sum condition), and at r=n the triangles alone give dimension binom(n−1,2). Thus the extra equality check at one/two missing rows is not a redundant variant of a triangle syndrome. Its locality is an intrinsic feature of this marked code.

Archive comparisons: [the original noisy Fermat residue trie](https://github.com/eliottcassidy2000/math/commit/5571e34075fb0f699ee41b48b517c9552289a7bc) likewise needs exact numbered error supports; [the four-port collision depths](https://github.com/eliottcassidy2000/math/commit/9891eb24e468b0fe3409811ab2de65eb3a561474) retain an extra label at the first ambiguous prime digit; and [the six-label ternary critical register](https://github.com/eliottcassidy2000/math/commit/9a47e19599874b3170ad0c1ba614b0235e57c023) is a distinct torsion comparison, not the p=5 code. No readout identification with the width-45 CRT arc is implied.
