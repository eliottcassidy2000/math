# Exact random-tree law at the retirement seam

The [cube boundary determinant](nemenyi-ternary-retirement-exact-spanning-tree-ratio.md), independently [obtained by Euler](https://github.com/eliottcassidy2000/math/blob/088947f0bf248b73ca4586b75e17868ab496bb05/research/euler-erdos600-retirement-exact-spanning-tree-seam.md), also gives a local probability law. This is the ternary retirement counterpart of the earlier Petersen-seam binomial laws. Compare unpadded cores at the same active dimension a≥2 and put κ=(a−1)/(1−2^(1−a))−1.

* In a uniform spanning tree of the XOR core the number of edges of the matching seam has law 1+Bin(a−1, 2/(κ+2)). In particular it converges in law to 1+Poisson(2).
* In a uniform tree of the union core, the degree of the restored origin has law 1+Bernoulli(1/3)+Bin(a−1,1/(κ+1))+Bin(a−1,1/(κ+3)), with independent summands. Its limiting law is 1+Bernoulli(1/3)+Poisson(2).
* In the union, the joint limit of (origin degree, seam edge count) is (1+Z+Pois(2),1−Z+Pois(2)), where Z is Bernoulli(1/3) and the three random terms are otherwise independent. Thus the two counts have limiting covariance −2/9, not zero. The one forced edge recorded by the second reflected channel chooses which carrier pays for it.

Proof: give matching edges weight v and origin edges weight t. With the origin deleted, the even and odd Laplacian blocks become L+tD and L+(t+2v)D. Boundary elimination as in the tree-count note shows their determinants are proportional to f(t) and f(t+2v), where f(x)=x(x+κ)^(a−1). Therefore the exact joint PGF, normalized at t=v=1, is
```
t (t+2v)/3 · [(κ+t)/(κ+1)]^(a−1) · [(κ+t+2v)/(κ+3)]^(a−1).
```
The weighted matrix-tree theorem makes this a count of the stated carrier edges. The factor (t+2v)/3 is an exclusive choice. Each of the a−1 trials in the last factor adds an origin edge with probability 1/(κ+3), a seam edge with probability 2/(κ+3), and neither otherwise. The remaining binomial comes from the first determinant. Consequently the exact covariance is −2/9−2(a−1)/(κ+3)^2. Since κ/a→1, either expand the PGF or use the elementary law of rare events to get the independent Poisson limits. For XOR the even block is unchanged by v and the odd determinant is proportional to f(2v), giving PGF v[(κ+2v)/(κ+2)]^(a−1). At a=2, deleting one edge of the XOR six-cycle yields one or two seam edges with probabilities 1/3 and 2/3, an independent check of the formula.
