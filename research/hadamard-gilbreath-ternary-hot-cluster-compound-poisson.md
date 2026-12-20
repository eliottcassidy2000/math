# Sparse ternary hot cells form geometric Poisson clusters

In the synthetic ternary absolute-difference model, take independent initial cells with P(x=1)=1−r and P(x=0)=P(x=2)=r/2, where 0<r<1. Call output value 2 hot. [The even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md) says that a depth-t site can be hot only on a wholly even initial interval of length t+1. On that interval its high bit is the Pascal XOR of the initial high bits.

**Exact run law.** Given the parity tape, an even run of length L contributes max(L−t,0) possible hot sites. Their indicators are mutually independent fair bits, across and within even runs. Indeed order the outputs of a run from left to right. The equation for each has rightmost coefficient one, and each successive output introduces a fresh rightmost input bit. The map from the fair original high bits to the clipped output is onto. The disjoint initial runs use disjoint random bits. In particular a specified site is hot with probability r^(t+1)/2.

**Rare-cluster limit.** Count the hot sites among the first N positions at depth t, with N,t→∞ and N(1−r)r^(t+1)→λ in (0,∞). The count converges to a compound Poisson law with Poisson(λ) proposals and cluster-size pgf
```
g(z) = (1−r)(1+z) / [2−r(1+z)].
```
Zero-size clusters can be dropped. In the uniform ternary case r=2/3, the rate of nonempty clusters is 3λ/4, and their size has generating function z/(2−z), i.e. a geometric law on 1,2,3,... with success parameter 1/2.

Proof: blocks between successive odd cells have independent geometric even-run lengths L, with P(L>=ell)=r^ell. So a block is active with probability r^(t+1), and conditional on activation E=L−t has the positive geometric distribution with parameter 1−r. Its hot count given E is Binomial(E,1/2), giving g. Use first a deterministic number floor(N(1−r)) of entire blocks. Rare independent activation converges to Poisson(λ), and each active block has exactly the displayed conditional mark law. To pass to the window, sandwich its number of odd cells between N(1−r)±N^(2/3) with probability 1−o(1) by the binomial variance bound. The deterministic index sandwich changes the marked count only if one of O(N^(2/3)) additional runs is active, an event of probability O(N^(2/3)r^(t+1))=o(1). A partially intersected first or last even run can matter only if it contains a length-(t+1) even interval crossing the corresponding boundary. A union bound gives O((t+1)r^(t+1))=o(1). These estimates also cover the t extra raw input positions in the last output cone.

The periodic [extinction clock](https://github.com/eliottcassidy2000/math/blob/4fc6efdb55d14a755a8220ba55bb4921562708a9/research/hadamard-gilbreath-ternary-tail-exact-rule90-lifetime.md) and this iid hot-cluster law describe different observables. In particular the result makes **no** assertion that cap-nine prime-gap tails have independent cells.
