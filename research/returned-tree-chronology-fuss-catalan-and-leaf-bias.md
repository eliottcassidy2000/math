# Ternary Catalan counts and a leaf bias in returned switch-tree histories

The [local chronology theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/13911e6f3d9fac8fa923a982101b4218fae99192/marked-matching-walk/tree-return-local-chronology.md), using [Goulden–Yong](https://arxiv.org/abs/math/0106039), says a named switch tree T on r labels and its returned r-cycle determine exactly the local time ordering of switches at each vertex. Interleavings of disjoint switches remain invisible. It gives prod_v deg(v)! compatible returned cycles for that T. Here is the exact aggregate of that information, and the difference between uniform histories and uniform distinguishable returns.

## Exact count and optimal guessing

There are r^(r−2) named trees and (r−1)! orders of any tree's edges. Thus the uniform history is uniform on r^(r−2)(r−1)! inputs. From the two reports (named tree, returned cycle), the probability of optimally guessing the entire history is exactly
```
  FC_(r−1) / r^(r−2),       FC_n = binom(3n,n)/(2n+1).
```
Proof: for any fixed report, all compatible histories are equiprobable, so a decoder can correctly pick exactly one of them. The number of distinct reports is the sum over trees of prod_v deg(v)!. In Prüfer coordinates deg(v)=1+a_v, sum a_v=r−2, and the number of trees with specified a is (r−2)!/prod a_v!. Therefore
```
  number of reports = (r−2)! [z^(r−2)] (1−z)^(-2r)
                    = (r−2)! binom(3r−3,r−2).
```
Divide by the number of inputs. Since relabeling acts transitively on r-cycles, the number of compatible named trees for any *fixed* returned cycle is exactly FC_(r−1), even though a true random history on that fiber does not choose those trees uniformly. This is also the classical noncrossing-tree count in the fixed cyclic order. At r=4 it gives 12 compatible trees and success 12/16=3/4, matching the star/path census. At r=5 it is 55/125, and at r=6 it is 273/1296. Stirling gives FC_n ∼ (sqrt(3)/(4 sqrt(pi))) (27/4)^n n^(−3/2).

This makes a ternary recursive carrier explicit: the counts FC_n have generating series T=1+z T³ and enumerate ordered ternary slot trees with n occupied nodes. This is an enumeration of chronology classes, not an identification with the physical lattice growth in the [toothpick cellular automaton](https://arxiv.org/abs/1004.3036); the carrier's three ordered slots store recursive choices, whereas that automaton suppresses exposed ends that meet.

## Uniform histories and uniform reports have different leaf laws

Fix one terminal cycle. If the named tree is chosen uniformly among those compatible with the cycle, a given vertex v has exact degree law
```
  Pr(deg(v)=d) = d · binom(3r−d−4,r−d−1) / binom(3r−3,r−2),
  1≤d≤r−1.
```
To prove it, first choose uniformly among all reports. Prüfer multiplicities have weight proportional to prod(a_v+1), the same law as a uniform weak composition of r−2 into 2r slots with two slots grouped per label. The displayed probabilities follow by taking a_v=d−1 out of that composition. Conditioning on a particular returned cycle preserves the exchange-invariant distributions of degree counts, by relabeling transitivity. It also preserves this one-vertex marginal, since the rotations of the fixed cycle are transitive on the labels.

For fixed d this tends to (4/9)d·3^(−(d−1)). In contrast a uniformly chosen history has uniform named tree before reading the return, with deg(v)−1 having Bin(r−2,1/r) law. Degree histograms (and one-vertex marginals) are again unchanged on conditioning on the returned cycle by the same conjugation and rotation arguments; the degree law now tends to 1+Poisson(1). In particular the leaf fraction tends to **4/9** if we sample compatible descriptions uniformly, but **1/e** if we sample the actual histories uniformly. The fractions concentrate: for the uniform report model the two-vertex composition formula tends to the product of the two one-vertex laws, and for the uniform tree the multinomial Prüfer counts do the same. Relabeling the cycle preserves the histogram variance, so this also holds under the fixed-cycle condition.

Thus even the exact returned cycle and the support of all its reconstructions do not justify putting uniform mass on them. The missing multiplicities are the numbers of permitted interleavings, not an unrecorded permutation sign. This is a finite sampling theorem, not a transfer to prime distribution.

Archive parallels: [the marked divisor box](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md) distinguishes equal totals from tagged multiplicity; [the cut-tail height shells](https://github.com/eliottcassidy2000/math/blob/bb1fdc4e80104d8ea97f58fda84f31274d55280f/research/berggren-odd-odd-regulator-resonance-local-height-overlap.md) distinguish clocks synchronized in different frames; [the original partner-bit return](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md) gives an example where one read does suffice for a narrower statistical question.
