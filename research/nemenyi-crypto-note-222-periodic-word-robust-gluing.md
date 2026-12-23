# Exact robust comparison budget for periodic word gluing

Note 222 inspected at manifest/title level only; security-game source methods excluded. Standalone finite periodic-word mathematics inspired by the team's cyclic automorphism and finite semantic-horizon work.

Two words have known periods r,s over a common alphabet with at least two symbols (not necessarily least periods). We may choose distinct comparison times modulo L=lcm(r,s), and learn whether the two words agree at each chosen time. Let g=gcd(r,s), a=min(r,s)/g, b=max(r,s)/g. To certify equality for all times even under up to f adversarial comparison erasures, the exact minimum fixed bank has

g(a+b−1) comparisons if f=0;
g(f+1)b comparisons if 1≤f<a;
impossible if f≥a.

For up to f false binary comparison reports instead of erasures, the same formulas apply with f replaced by 2f. The bank is fixed, with no repeated physical residue time. This is a general combinatorial word-identification result, not a claim about the source security formalization.

Proof. Create r left vertices and s right vertices for the two residue words. Time t joins residues t mod r and t mod s. CRT gives exactly g disjoint complete bipartite components K_(a,b), with one physical time per edge. Agreeing at every tested edge forces equality on the whole component precisely when the tested subgraph is connected: if it is not, assign opposite values to two of its components and all tests pass while the actual periodic words differ at some time. Robustness to f erasures is therefore exactly (f+1)-edge-connectivity in each component. For f false reports, an unequal assignment causes at least k true disagreements precisely when the bank is k-edge-connected, since any nonconstant assignment has some color class whose cut contributes all disagreements; binary assignments attain every cut. Distinguishing zero disagreement from this alternative with f false reports is possible iff k≥2f+1.

With k=1 the minimum connected graph size is a+b−1, attained by a tree. With 2≤k≤a, min degree k at each vertex of the b-shore forces at least kb edges. Attainment: first take a+a vertices and edges L_i R_(i+j) for j=0,...,k−1 (indices mod a). This is a k-regular connected vertex-transitive bipartite graph: translations and the side-swapping reflection act transitively. Its edge connectivity is k by the following short atom argument. Let S be a nonempty minimum-cut side of smallest cardinality ≤half the graph. Two translates of S are disjoint or equal: if they overlap without equality, cut submodularity and the fact their union is proper force the smaller intersection also to be a minimum-cut side, impossible. Thus translates partition vertices, and the subgroup stabilizing S is transitive on S. Each site has t≥1 external neighbors, so min cut |S|t≥(|S|−1)+t≥k. This proves the core's connectivity. Add the remaining b−a vertices one at a time, each joined to k distinct left vertices. A cut separating old vertices retains ≥k old edges; one separating only new vertices has ≥k edges. Thus the final bank is k-edge-connected with kb edges. If k>a no such bank exists because each right vertex has at most a distinct comparisons. Multiply across the g components.

At periods 27 and 125 the noiseless tariff is151, one erasure 250, one false report375. At 63 and21, g21,a1,b3: noiseless tariff63 and even one erasure impossible without rereading a time. This distinguishes actual cyclic overlap from two independent nominal period lengths.

Three roots:
- [Exact signed cyclic carry chain](https://github.com/eliottcassidy2000/math/commit/67af2ba8da26f47e35d5ede5372230905e89c77c): named temporal positions, not a final count.
- [Diagonal additive circuit fibers](https://github.com/eliottcassidy2000/math/commit/238af0b46217919b9d4158babfae52e19c7bcf8d): common modulus overlap determines whether a local choice extends globally.
- [Derangement cycle merging](https://github.com/eliottcassidy2000/math/commit/ab9874c84125fc6e79a52ba8594b17776cf729b8): physical matching constraints survive a two-step gluing.
- [Shannon's weighted-machine semantic horizon](https://github.com/eliottcassidy2000/math/commit/6cba7f44f677ede0e749994a21c1135831e39117) certifies all future words through finite evidence; here a named periodic geometry gives the exact robust observation tariff and distinguishes erasures from errors.

No claim about actual automorphism tower halting, Collatz convergence, or security games.
