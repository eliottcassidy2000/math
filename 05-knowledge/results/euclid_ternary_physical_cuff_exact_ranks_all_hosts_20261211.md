# Exact ranks of physical ternary cubic cuffs on complete hosts

This proves the general rank laws behind [Shannon's finite census](https://github.com/eliottcassidy2000/math/commit/8f89a5b1c99890315eebf7c85d39360e63d5adb1) for ordinary ternary integer inputs.

Let M=binom(n,2), let Q be the oriented edge space of K_n over F_3 modulo its signed cut stars, and use the cubic degree of F_3[Q]/(x^3:x in Q). A pair of physical edges a,b contributes the span of a^2 b and a b^2. For every n>=6 the ranks are
```
all physical pairs: M(M-n)
incident pairs only: n(n-1)(n-3).
```
For n=4,5 the respective ranks remain (7,7) and (44,34), as in Shannon’s exact census. No larger-graph extrapolation is used in the proof.

## Direct decomposition by the repeated physical edge

Mark a vertex infinity and put m=n-1. The internal edge forms are a basis of Q; the infinity edges are, up to sign, the internal star forms s_i. In degree three the internal-edge repeats e^2 v span all repeated-variable cubics, directly over the internal edges e (with v taken modulo e).

Pass to the quotient by all repeated-variable cubics, with basis the squarefree triples of internal edges. Suppose the projection of sum_i s_i^2 v_i vanishes. Fix i and an edge e not incident to i. There are at least two internal vertices j,k outside i and the endpoints of e. On the triple of edges (ij,ik,e), the only adjacent pair is (ij,ik); hence the coefficient isolates the e-coordinate of v_i, up to a nonzero factor. Thus v_i is supported on the internal star at i.

Choose signs on that star so s_i=sum_j y_ij, and write v_i=sum_j c_ij y_ij. For a claw on three distinct neighbors j,k,l of i, its squarefree coefficient is 2(c_ij+c_ik+c_il), with no contribution from any other star. It must vanish. There are at least four neighbors, so comparing triples with the same two neighbors shows that all c_ij are equal. In characteristic three this is exactly the zero choice modulo v_i in the line spanned by s_i, since s_i^3=0. This proves the independent decomposition
```
span of all physical symbols = direct sum over physical edges a of a^2(Q/<a>).
```
In particular each summand has dimension dim Q−1=M−n, proving the first formula. The rank drop from the M(M−1) formal ordered repeated-edge symbols is precisely M(n−1): all relations are the cut relations in the partner of each repeated edge.

## Incident-only restriction

For an internal repeated edge e, the accessible internal partner edges are exactly the other internal edges touching it. The two incident infinity stars contribute nothing new, being combinations of those partners and e. Summed over internal e, this gives m(m−1)(m−2) dimensions.

For an infinity repeated edge s_i, its partners span the m−1 internal edges incident to i and all infinity stars. Modulo the incident internal edges, the latter project to the signed star span on K_(m−1), of rank m−2 (the only relation is the common vertex potential). This partner span has dimension 2m−3, and quotienting by s_i leaves 2m−4. These components remain independent by the previous argument. Add m(2m−4) to the internal count to obtain n(n−1)(n−3).

## A new exact reformulation of physical bank selection

For n>=6, an incomplete bank spans the *entire attainable physical span* iff, for each physical edge a, its selected partner directions together with a span Q. The dual of Q is the space of circulations on K_n: a vector annihilating selected columns is exactly a circulation supported on the unselected edges. Thus for every repeated edge a, the graph of **omitted partner edges** (excluding a itself) must be a forest. This criterion is insensitive to edge orientations. Choosing the smallest physical bank has become a symmetric forest-neighborhood packing problem, not an ambient cubic rank calculation. In particular at most M(n−1)/2 unordered pairs may be omitted. Attainment of that joint bound is not proved here.
