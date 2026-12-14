# Sharp asymptotic modular entry budget at every fixed noise distance

Work in the [even-cut modulus-two repair model](https://github.com/eliottcassidy2000/math/commit/a8ed3e3c3dc684c91d66f43764e4529d0b70ebb3). Fix a target minimum distance `D≥4`, sufficient for `2s+e≤D−1` wrong answers and known erasures. Set `a=ceil(D/2)` and `b=D+2−a`. The minimum fixed number of individual labeled reads at even side size n is
```
m_D(n) = [2ab/(a+b)] n + O_D(1).
```
The upper bound uses distinct entries for all sufficiently large n. Thus two wrong answers (D=5) cost `24n/7+O(1)`; D=6 costs `15n/4+O(1)`. The theorem is an all-distance fixed-D slope, not an exact additive budget or a statement with D growing with n. At D=4 it is consistent with the [exact finite-defect formula](https://github.com/eliottcassidy2000/math/commit/c90774eb994984c63934fae90d5776d180914f0c).

## Lower bound: charge each end of a read by reciprocal degree

Every pair of vertices is an even shore, so at most one vertex has degree <a. A pair joined by an edge has degree sum at least D+2 (above that if the edge repeats). Thus on any edge not incident to the exceptional vertex, the sum of the two reciprocal degrees is ≤1/a+1/b: under degrees ≥a and sum ≥a+b, convexity gives its maximum at (a,b) or (b,a). The reciprocity charge sums to one per nonisolated vertex. A positive-degree exceptional vertex has charge one and its neighbors' charges along those same incident edges total at most one, because their degrees are at least D+2 minus its degree and in particular at least its degree. An exceptional isolated vertex costs just one missing vertex charge. Hence `2n−2≤m_D(n)(1/a+1/b)`. This lower bound allows repeated reads.

## Biregular building blocks

For each large k there is a simple bipartite graph G with `bk` vertices of degree a and `ak` vertices of degree b, and with every cut having ≥D edges except possibly the singleton shores and their complements. Here is a configuration proof.

Match the `N=abk` stubs uniformly. A shore containing ℓ low and h high vertices has A=aℓ low stubs and B=bh high stubs. If its cut has fewer than D edges, its internal stub match count s satisfies `A−s+B−s<D`, in particular |A−B|<D. The probability of that fixed shore and fixed s is `binom(B,s) binom(N−B,A−s)/binom(N,A)`, at most `N^(D−1)/binom(N,A)`. The vertex choices satisfy
```
binom(bk,ℓ) ≤ binom(N,A)^(1/a),
binom(ak,h) ≤ binom(N,B)^(1/b):
```
partition the stub bank into a or b copies and take the stipulated number from each copy. Also `binom(N,B)≤N^(D−1) binom(N,A)`. Take the complement if necessary so A≤N/2. Because `1−1/a−1/b>0`, summing over all ℓ,h,s with A≥A₀ for a sufficiently large fixed A₀(D) is o(1): replace binom(N,A) by binom(N,A₀), and all other factors cost fixed powers of N.

The remaining shores have bounded size because A<A₀ and |A−B|<D. With probability 1−o(1), **no** bounded vertex set spans more edges than vertices: for each bounded pattern on j vertices with j+1 edges, the configuration embedding expectation is O(k^j k^(-j−1)). This statement is for a fixed bound depending on D. Simplicity occurs with probability bounded away from zero. For completeness, the count of pairs of parallel labeled edges has factorial moments tending to those of Poisson mean (a−1)(b−1)/2. In each fixed moment, disjoint vertex pairs give that power of the mean by uniform stub matching; overlapping patterns contribute O(1/k). Indeed each connected component of a union of paired parallel-edge events has at least twice the number of edges of its simple support, and hence more edges than vertices unless it consists of just one doubled vertex pair. Extra parallel edges on that one pair also make edges exceed vertices. The fixed Bonferroni bounds for the zero count then give the positive limit exp(−(a−1)(b−1)/2). So simplicity and both high-probability conditions can be imposed together.

In such a simple configuration, each connected component of an induced bounded shore is a tree or has one cycle; otherwise its own vertices violate sparsity. A tree component with an edge contributes at least a+b−2=D crossings, starting with that edge and adding vertices of degree at least two. A unicyclic component has a cycle of length at least four with at least two high vertices, and its crossing count is at least `4(a−2)+2(b−a)=2D−4≥D`. Adding tree vertices cannot lower the count. If a bounded shore consists only of isolated vertices and is not a singleton, its crossing count is at least 2a≥D. This completes the proof of the building block claim.

## Parity gluing and exact side sizes

Take k even and two copies of G. Swap their row/column roles so that together each shore of the probe bipartition has `n₀=(a+b)k` vertices. Each copy has even total order. Add D distinct cross-copy edges between available opposite-side vertices. An even cut splitting exactly one copy cannot isolate a singleton on that copy (including the co-singleton case), by parity. If it splits both, the two internal widths are each at least a, hence together ≥D. If it splits neither and is nontrivial, it separates the copies and crosses the D added edges. The graph has `2abk+D` reads.

For arbitrary larger even n take largest even k with n₀≤n, and pad by j=n−n₀ rows and j columns, where j<2(a+b). Take D old rows and D old columns and complete their K_(D,D) bank, adding only absent entries. Join every new row to the D selected old columns and every new column to the D selected old rows. Any cut splitting the anchor bank has width at least D within that bank; if the bank is intact, moving any new site away from it already crosses D attachments. Otherwise all 2j additions have the anchor's parity, so the even cut restricts to a proper even cut in the old code. This costs only O_D(1) additional distinct reads. No assertion here uses a physical graph theorem for an unbounded D or assumes all bounded cuts are merely balanced.
