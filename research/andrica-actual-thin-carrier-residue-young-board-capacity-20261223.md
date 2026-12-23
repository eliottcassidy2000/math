# Actual thin rough triprime carriers decompose into prime-residue Young boards

This gives a capacity saving for **arbitrary actual triples in a thin factor collar**, not just missing triples in the designated central index rank. First isolate the integer *additive* sum carried by the products. Then read the prime wheel on that same sum rather than only index order.

Assume distinct odd prime labels q_1<...<q_v all lie within D+1 of r=P^(1/3), with span D<=sqrt(r)/10. Mark all distinct-index products in (P,P+H], H<=2sqrt(P)+1. If there are none the conclusions are trivial; otherwise the proximity to r follows from the span.

## 1. Every actual product has the same additive sum

Write q_i=q_1+u_i, 0<=u_i<=D. A product has expansion
  q_1^3 + q_1^2 (u_i+u_j+u_k) + q_1(u_i u_j+u_i u_k+u_j u_k) + u_i u_j u_k.
The first variable coefficient is an even integer. If it differs between two products, their separation is at least 2q_1^2-3q_1D^2-D^3=(2-.03-o(1))r^2, exceeding H=O(r^(3/2)) for large P. Thus all actual triples have one exact common additive sum S'=q_i+q_j+q_k. This does not say that the converse holds.

## 2. The pair-board capacity lemma

For finite increasing integer sets A,B of sizes a,b, the pairs (i,j) whose sum A_i+B_j belongs to a prescribed set of c integer values meet any monotone chain in at most c cells. The a by b grid has disjoint chains of lengths a+b-1-2k, k=0,...,min(a,b)-1: peel the first row followed by the last column, then recurse on the remaining smaller rectangle. Hence the number of ordered pairs is at most
  F(a,b,c)=sum_(k=0)^(min(a,b)-1) min(c,a+b-1-2k).
In particular F(a,a,c)=a c-floor(c^2/4) for c<=2a, and a^2 for c>=2a.

If two factors belong to one residue class with a labels and the third to another with b labels, each unordered pair in the first group has at most one admissible third label, and the ordered pair count is <=F(a,a,b). Removing diagonals can only lower the count, so the triple count is <=F(a,a,b)/2.

## 3. A 20-percent uniform central-capacity loss when S' is nonzero mod 3

All labels are coprime to 3 for large P. If S' is +1 modulo 3, each actual triple is of type (+,+,-); if -1 the signs reverse. Let a be the number of majority-type labels (the repeated class), b=v-a the number of minority-type labels, without assuming a>=b.

If b<=2a, the lemma gives
  E <= (a b-floor(b^2/4))/2
     <= v b/2-5b^2/8+1/8 <= v^2/10+1/8.
If b>2a, E<=a^2/2<v^2/18. Thus E<=v^2/10+1/8 uniformly, compared with the ambient rank-layer bound v^2/8+O(v). This restricts the entire actual hypergraph, regardless of which rank in the sorted index poset its triples occupy.

If S'=0 modulo 3, each triple is monochromatic (+,+,+) or (-,-,-). Erdős's earlier antichain bound applied separately to a and b gives E<=(a^2+b^2)/8+O(v)=v^2/8-ab/4+O(v). Hence a carrier approaching maximal capacity needs S'=0 mod3 AND almost all labels in one mod-3 class.

## 4. General finite residue envelope
For any odd modulus M coprime to every prime label, let n_s be the number of labels of each unit residue s. All ordered actual triples are bounded by the sum of pair-board capacities:
  E <= (1/6) sum_(s,t,u : s+t+u=S' mod M) F(n_s,n_t,n_u).
This follows by using the admissible sums S'-q_z for the third group, then forgetting possible repeated vertices; actual distinct triples contribute exactly six ordered triples. It permits a precise finite residue inventory optimization on arbitrary M, rather than assuming uniform prime endings. If each residue has roughly v/phi(M) labels, the expression is directly computable. It is a one-way necessary condition, and equality requires simultaneous compatibility of the pair boards.

## Checks and roots
For 0<=a,b<=200 the pair-board chain lengths and closed formula agree (direct integer summation). The quadratic maximum for the mod-3 mixed type is exact up to the displayed rounding 1/8. The arithmetic capacity proof uses no equidistribution of primes in the collar.

- [Erdős general sorted triple antichain capacity](https://github.com/eliottcassidy2000/math/commit/a326eae7d049b77112ab9154f1ad5e4f4f46a6fe): original v^2/8+O(v) capacity.
- [Prime-gap color hole count](andrica-central-young-gap-color-hole-bound-20261223.md): actual integer gaps rather than unmarked rank.
- [Gilbreath sparse-edit curvature](gilbreath-sparse-edits-shared-curvature-prime-block-bound.md): exact integer carries force a common comparison layer.
- [Weil rational-scale kernel](https://github.com/eliottcassidy2000/math/commit/3ba772133fb060d26162b093105c3da1801f58bd): multiplicative product precision separates the leading additive coefficient before inverse rank is needed.

Scope: actual thin cube-root collars only. A failed Andrica interval has not been shown to force such a collar, the residue counts are not assumed equidistributed, and the general residue capacity does not by itself prove Andrica.
