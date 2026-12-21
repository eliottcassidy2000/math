# All dyadic depths: the full residual clock stabilizer acts freely

For full dyadic depth n=2r≥8, start with a maximum repaired pure-switching chart. Say clock-preserving relabeling means an affine relabeling whose linear part centralizes the *specified* Jordan generator J=1+t. Then the exact number of classes modulo vertex switching and these relabelings is
```
2^( 2^(n−1)/n − 1 − n/2 + log₂ n ).
```
In particular depths eight and sixteen give 2^14 and 2^2043. The whole residual stabilizer, not just [Euler's explicitly free subgroup](https://github.com/eliottcassidy2000/math/blob/ce33fb2afbd0ec3dc08e73087176fc73c5f1bdb6/research/euler-frobenius-dyadic-free-top-involution-bank.md), acts freely. The extra [depth-sixteen order-four element](https://github.com/eliottcassidy2000/math/blob/main/research/frobenius-depth-sixteen-exact-unmarked-clock-chart-count.md) exemplifies the general proof but is not needed for the count.

## Every involution modulo the clock lifts to one before quotienting

Let G be the unit stabilizer of the canonical high form (parameter 1+u in the [norm chart](https://github.com/eliottcassidy2000/math/blob/bc659469c539b918f42053980e9abf65fa24fb8b/research/frobenius-all-rank-square-form-centralizer-orbits.md)), and J the Jordan generator. Suppose the class of g in G/⟨J⟩ has order dividing two, so g²=J^k. Every square in F₂[t] has t-coefficient zero, while the t-coefficient of J^k is k mod 2. Hence k is even, and multiplying g by J^(-k/2) gives an actual involution in G. This step rules out a lost torsion bit in the quotient.

## The actual involutions are exactly Euler's subgroup times the clock involution

Write a unit squaring to one as 1+w. The square condition means w lies in t^rA, where A=F₂[t]/t^n. Products of any two such w vanish. Its norm is one iff w*=w. The fixed-subring basis from the norm chart then gives
```
w ∈ span(u^(r/2), u^(r/2+1), ..., u^(r−1), v),    v=t^(n−1).
```
On this ideal the high quadratic form is the coefficient of t^r. Thus q(w) is the coefficient of u^(r/2). The functional B(1,w) is the coefficient of v in that fixed-space basis: B(1,v)=1 and B(1,u^j)=0 for r/2≤j≤r−1. To see the latter, extract coefficient n−1−2j from (1+t)^(r−1−j)(1+u). For j≤r−2 this polynomial has degree at most r−j, smaller than n−1−2j. For j=r−1, the required degree is one and 1+u has no linear term. As the polarization is already preserved, form invariance is equivalent to q(1+w)=q(1), i.e. q(w)+B(1,w)=0. There is therefore exactly one linear constraint on the fixed coordinates: the first and last named coefficients agree.

The subgroup H=1+span(u^(r/2+1),...,u^(r−1)) is the zero-value slice of the common bit and is Euler's free group. The other slice is H times J^r=1+t^r: this is in G, has norm one, is an involution, and its coefficient at u^(r/2) is one. Thus the two-torsion of G is exactly H×⟨J^r⟩, and that of G/⟨J⟩ is exactly the embedded H.

## The count

Any nontrivial element of the finite abelian 2-group G/⟨J⟩ has a power of order two. That power lies in H and has no fixed orientation by Euler's commutator argument. Thus the whole residual group acts freely. At rank n, |G|=2^r and |⟨J⟩|=n. There is one orbit of maximal repaired supports and the form stabilizer equals its support stabilizer (all high forms agree on the deleted ideal). On a fixed support there are 2^(o−1) switching classes by [the marked census](https://github.com/eliottcassidy2000/math/blob/3ceed662c2ef5d535419c4fd2ef844cb184aba8f/research/euler-frobenius-all-rank-maximal-chart-orientation-census.md). All retained direction orbits have length n, so o=2^(n−1)/n. Dividing by the residual stabilizer order 2^r/n proves the formula.

This uses the exact square law to transport torsion before and after a quotient, the same distinction as a marked clock versus its cokernel. The first and last coefficients are a two-ended Ferrers carry, and the free-action argument prices the actual matching seam rather than just counting the support. Relabeling J to another generator, or ignoring the clock altogether, is a different census.
