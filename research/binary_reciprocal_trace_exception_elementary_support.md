# An elementary Laurent-polynomial test for zero-defect reciprocal traces

Let q=2^e and let reciprocal row covectors on F_q be l_x(h)=Tr(h/x) for x≠0 and l_0=0. For nonzero distinct x,y, the additive comparison bit is Tr(x/y+y/x). For an edge from 0 to any nonzero row it is Tr(1)=e mod 2. [Turing's elliptic-curve route](https://github.com/eliottcassidy2000/math/blob/58292cf77094bf50159fdcd8b93fa6a1f0de158d/research/additive-seam-64-all-minimizers-three-bit-pullbacks.md) shows that every edge is good only over F₂ and F₈. Here is an elementary proof using polynomial supports.

On the multiplicative group, write t=x/y. All pairs of nonzero distinct rows are good exactly if the class
```
sum_(i=0)^(e−1) (t^(2^i)+t^(−2^i))
```
in F₂[t]/(t^(q−1)−1) equals the indicator of t≠1. Since q−1 is odd, that indicator is represented by
```
1 + (1+t+...+t^(q−2)) = t+t²+...+t^(q−2).
```
Both sides are degree-less-than-q−1 functions on the q−1 distinct nonzero field elements after reducing exponents, so equality of functions is equality of those polynomials. The first support has size at most 2e, while the second has size q−2. Hence e≥4 is impossible. At e=2 the two sign orbits coincide and cancel; at e=3 they are the disjoint sets {1,2,4} and {6,5,3}, which exhaust the needed exponents. At e=1 the condition on the multiplicative group is vacuous. The edge from zero is good in both surviving odd degrees.

The same argument decides Tr(t^k+t^(−k))=1 on all t≠1: k must be a unit mod q−1, since any nontrivial k-th root of unity otherwise gives a zero. A unit simply permutes F_q*. This isolates the arithmetic of the three-bit building block without a point count or a classification of row maps; it does not constrain other, genuinely nonreciprocal constructions.
