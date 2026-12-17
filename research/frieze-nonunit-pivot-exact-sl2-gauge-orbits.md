# How much of a nonunit frieze pivot survives a change of frame?

[Kaczynski counted fixed-pivot completions](https://github.com/eliottcassidy2000/math/blob/3c70aaaf945ca8bbe0dc292179ad504d661b2e19/research/frieze-tournament-simplex-marked-return-multiplicity.md): over Z/p^e a pivot of valuation a<e leaves p^a independent choices per extra column. Here the pivot vectors may change, and two full realizations are equivalent only under the same determinant-one change of the two-row frame, with vertex labels unchanged.

For any compatible nonzero bracket form on n marked columns whose minimum valuation is a<e, the number of SL₂-orbits is
```
p^(a(n−2)) · sum_{0≤b≤floor(a/2)} p^(a−b) · (1 + [2b<a]/p).
```
It is independent of e (once e>a). At valuation zero there is one orbit; valuation one gives (p+1)p^(n−2); valuation two gives (p²+2p)p^(2n−4). In particular the fixed-pair multiplicities do not disappear into a gauge choice.

**Reduce the edge form, not the labels of actual ports.** Algebraically a common invertible change of the n vertex coordinates puts the edge form into p^a e₁∧e₂. Right changes commute with the left SL₂ action, so this does not change orbit counts. It is not a geometric permission to move or mix ports.

**Stabilizer of the pivot also fixes the rest.** Let the pivot matrix M have Smith exponents b,c=a−b, b≤c. Left and right invertible changes of M put it in diagonal form; left conjugation preserves the group SL₂. The determinant kernel of the two pivot columns then consists of columns with coordinates divisible by p^(e−c), p^(e−b), respectively. It is contained in the span of the two columns (e−c≥b and e−b≥c), so fixing the pivot pointwise fixes every possible extra column. Every canonical pivot orbit therefore has p^(a(n−2)) full orbits over it, not a quotient of that number.

For the diagonal pivot, the stabilizer consists of I+E with first column of E divisible by p^(e−b) and second by p^(e−c). The quadratic determinant term vanishes as 2e−a>e, so the diagonal terms must sum to zero. The off-diagonal entries give p^(b+c) possibilities and the diagonal terms p^b. Thus the stabilizer has order p^(a+b).

**Count by content.** The number of 2×2 matrices modulo p^E with a specified determinant of valuation A<E is
```
p^(3E)(1−p^(-2)) sum_{t=0}^A p^(-t).
```
A first column of content p^t contributes p^(2(E−t))−p^(2(E−t−1)) choices and its determinant functional has p^(E+t) preimages of the specified value. For determinant p^a modulo p^e and content at least p^b, write M=p^b M'. The constraint on M' is at precision e−2b, with valuation a−2b, so there are p^(4b) choices of extra digits per reduced M'. On dividing this count by |SL₂(Z/p^e)|, the ratio is p^(−2b) times the geometric sum from 0 to a−2b. Subtract the analogous expression for b+1 to get exact content b. The difference is p^(−2b)(1+[2b<a]/p). Multiply by the stabilizer to get the displayed answer. Tested all pivot matrices and counted their stabilizers directly modulo 4, 8 and 9.

Three archive links motivate retaining these marks. The [Berggren–Farey four-port chart](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md) preserves a parent and three named sides; the [positive-frieze Catalan count](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/heraclitus_positive_frieze_factor_pair_catalan_counts_20261215.md) counts completions after a boundary mark, rather than rotations; the [precision simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/d72b5d9919770fe6636c88834718efb8020aa007/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) splits ambiguity over components, whereas here it splits over stabilizer types of a pivot. This does not construct a Mondrian port or control Euclidean packing.
