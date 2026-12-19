# Common bias sees scores; shared private bits see named cut collisions

Start with [Hardy's private-bit tournament carry](https://github.com/eliottcassidy2000/math/commit/7d9c14e564563b135ea7870cd50ef3fe6ef765ef). Let S be the set of selected vertex bits. A directed edge contributes its private bit precisely when it belongs to the outgoing cut δ⁺(S). The signed output is (-1) to the sum of these contributions.

**All uniform tunings are score-blind.** Select vertices independently with a common probability x, and make each private-bit sign have common mean z, independently. The signed mean is
```
sum_S x^|S| (1−x)^(n−|S|) z^[sum_(v∈S) d⁺(v) − binom(|S|,2)].
```
Each internal arc contributes once to the total outdegree, giving the exponent. The whole two-parameter function determines exactly the score multiset: differentiate at x=0 to obtain sum_v z^d⁺(v) minus n. It cannot in general recover the Hamiltonian-path count, or observe how the actual cut edges line up.

**The same private panel in two views breaks that alias.** Draw one fair private-edge panel, and then two independent fair vertex masks S,T. The product of their two signed outputs averages to the indicator δ⁺(S)=δ⁺(T) over the private panel. Thus its expectation is 4^(−n) times the number of ordered cut collisions. Those pairs admit an exact description. If S and T are incomparable, an edge between S\T and T\S belongs to exactly one outgoing cut, impossible. For S⊂T, put U=T\S and W=V\T. Equality is equivalent to all cross-edges between U and S pointing U→S, and all between W and U pointing W→U. The edges S→W are the common cut and are unrestricted. For any intermediate S⊆R⊆T, the same cut survives precisely when R\S is a final segment of the ordered strong components of the tournament on U. This explains why multiplicities are about named comparison relations, not only the number of arcs.

**Concrete size-five split.** Index vertices 0 through 4 and list outgoing-neighbor bitmasks. The rows (24,5,1,6,14) and (16,9,3,5,14) both have sorted scores (1,2,2,2,3), hence agree at every uniform tuning. Their Hamiltonian-path counts are 11 and 15 by the usual ending-vertex recursion. For their outgoing-cut fibers, the first has 22 singletons, two doubles and two triples; the second has 18 singletons and seven doubles. Therefore the two-view biases on the *same* edge panel are 48/1024 and 46/1024. If the private panels are resampled independently, the product simply factors and the alias persists.

This is a finite carry construction: literally reusing a relational register, rather than learning its marginal response at all parameters, distinguishes the two metagraph orientations. It is not a prime-gap distribution claim.