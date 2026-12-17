# Two quiet walls can hide many mismatches: the sharp binary Pascal budgets through eight reports

[Parmenides's single reflected defect law](https://github.com/eliottcassidy2000/abstract-structures/blob/df0cecc6d9259d5281f44b34a8a5d9df40a9a3d1/concepts/exact-vs-noisy-traces/twin-cubic-cross-root-lag-squarefree-gates.md) counts the disagreements caused by one pair. Several pairs can cancel. Let K=2^m, compare the left and right boundary bits on every row of the absolute-difference triangle of a length-K binary row, and suppose the two original endpoints agree. For m≥4 the exact minimum number of mismatched reflected input pairs among **nonidentical** walls with at most t differing reports is:

| t | 2 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|
| minimum mismatched input pairs | K/4 | K/8 | K/16 | K/16 |

An odd t gives the preceding even budget; t<2 cannot report a nonzero endpoint-agreeing defect. In particular the six- and eight-report budgets are tied, not successive binary halvings. This is a binary collar theorem, not a claim that the prime input becomes or stays binary.

## The exact code

Index addresses by subsets of {1,...,m}. Write a(A)=x(A)+x(A^c) in F₂. Then d(S)=sum_(A⊆S) a(A) is the boundary disagreement report, by Lucas. Since the binary zeta transform is an involution,
```
a(z)= sum_S d(S) ∏_(i in S) z_i
```
on the Boolean cube. Thus the reflected input is the truth table of a Boolean polynomial invariant under simultaneous bit complementation. Its ordinary Hamming weight is twice the number of mismatched input pairs, while the number of nonzero monomials is the trace weight. Equal endpoints say d(empty)=0, and invariance evaluated at the zero vector implies every trace weight is even (also without the endpoint condition, the nonconstant part is even).

Every nonzero reduced Boolean polynomial of degree j has truth-table weight at least 2^(m−j). One direct proof is induction: if both restrictions to the last coordinate are nonzero, sum their two bounds; if exactly one is nonzero, the missing half factors as z_m or 1+z_m, and the surviving polynomial has degree at most j−1.

## Why degree cannot grow as fast as trace sparsity

For an invariant polynomial of degree j>0, each (j−1)-face lies in an even number of the top j-monomials, by replacing z by z+1. Fix one top support S (size j). For each i∈S choose a different covering top support S_i=(S−i)∪{v_i}, v_i outside S. This needs at least j+1 top monomials. If exactly j+1 occur, all v_i must agree: for v_i≠v_l the face (S−{i,l})∪{v_i} appears only once in the named supports. Hence a minimum top group is the entire boundary on j+1 variables. For that boundary, the change under z↦z+1 has coefficient j+1−s modulo two on every strict s-subset of its variable set.

* Two reports force degree at most one. Four reports force degree at most two: the only possible cubic top group has four terms and its change is a nonzero linear sum.
* With six reports, degree five would require its six-term boundary; its shift change is nonzero. Degree four can have five top terms, but their change contains all ten quadratic terms on five variables, and the one remaining term could cancel at most three. Six top terms of degree four are impossible: if not all v_i agree, the single extra term must contain both exposed faces for each mixed pair i,l, forcing it to equal (S−{i,l})∪{v_i,v_l}. There is more than one mixed pair. If all agree, the single extra term cannot by itself have zero top boundary.
* For eight reports, degrees seven and six are impossible: a minimum top boundary has a nonzero shift change, and for degree six its 35 quartic terms cannot be covered by one spare term. A nonconstant group of v_i needs at least j−min(class size) extras, since for one fixed i the exposed faces can never share a new support: the union of two is the already chosen S_i. For j=6 that excludes one spare and for j=5 it excludes two spares. An all-equal v_i group allows the top boundary to be subtracted; a remainder of one or two top terms cannot be a top cycle. At degree five the six-term minimum's shift change contains all twenty cubic terms, too many for two spare quartic terms. Degree eight or more already needs at least nine top terms.
* Finally consider degree four with at most eight reports. Five top terms leave at most three cubics, covering at most nine of the ten exposed quadratics; an all-equal v_i group cannot leave only one, two or three extra top terms. For nonconstant v_i there are at most three extra terms. A grouping into 2+2 has eight exposed faces (four for each of its two outside labels); each extra term covers at most two. Indeed an extra using both outside labels has only two slots in S and covers at most one face of each label; a one-label extra with three slots in S covers at most two because the S-pairs are the edges of a four-cycle. With two or more singleton groups, each singleton needs all three extra terms, one per exposed face. Two distinct singleton labels can be covered together only for their shared missing pair, at most once. The remaining grouping is 1+3. All three extras must cover a face of the lone label, and each must also cover the opposite face, so the extra terms are precisely (S−{i,l})∪{v_i,v_l} for the three pairs through that singleton i. The eight terms are then the sum of two boundaries on different five-variable sets, differing by the exchange of one label. Their quadratic shift changes do not cancel, and there are no spare terms. This rules out degree four.

The weight bound now gives every lower bound in the table. Sharp witnesses use only two, three or four coordinates. For t=2 the polynomial z1+z2 works. For t=4 one can use (z1+z2)(z2+z3). For t=6 fix four coordinates to either 0011 or 1100 and leave all others free; the unique reduced polynomial has all four cubic terms and just two quadratics. For a witness with exactly eight reports take instead 0001 or 1110 on those four coordinates. These attain the same K/16 reflected pairs. None includes the original endpoint defect.

More generally, require the first l marked variables to equal one fixed pattern of weight w or its complement, with 1≤w<l. The number of reflected input mismatches is K/2^l, and the trace cost is exactly 2^w+2^(l−w)−2: this is Parmenides's count on the smaller cube tensored with free directions. It gives balanced constructive witnesses at every scale, with optimality proved above only through eight reports.

## Replay and archive trails

Enumeration over all nonzero reflected masks with equal endpoints for m=2,3,4,5 checked 32,902 inputs. For K=32 the exact minima at trace weights 2,4,6,8 are 8,4,2,2; at trace weight 10 a single reflected pair suffices. An explicit script accompanies the note.

Lateral sources: [cluster sizes behind the naturals](https://github.com/eliottcassidy2000/math/commit/100628455f65972e772359cf8bd1494c37691485), [Golomb feedback sets for symbolic expanding cycles](https://github.com/eliottcassidy2000/math/commit/4648dbe212305333bcf952ebfd8bec2f4fdbb272), and [octahedral density-one versus pointwise coverage](https://github.com/eliottcassidy2000/math/commit/ad341826050150edd73eae676e977d3a7a119611). Here local monomial clusters, selected checks and worst-case versus density observations turn out to be genuinely separate levels.
