# Four-point trits recover one transverse edit in at most q reads

Fix a known binary eight-flat optimum, with fiber direction K of codimension three. The input is the unchanged board or one transverse edit (nonzero form vanishing on K). A fixed probe returns a named affine two-plane's bad-pair count modulo three. The [exact detection budget](https://github.com/eliottcassidy2000/math/blob/81964813e032dbcf6b245569055c3dc4d0d6b96b/research/additive-seam-exact-flat-probe-detection-transverse-edits.md) is q/2 even for up to two edits, but **recovering a single edit** needs more. For dim K>=3 the optimal fixed budget R satisfies
```
                    ceil(12q/13) <= R <= q.
```
Both bounds are for the same four-point scalar-trit oracle, not an edge-query count. The exact finite or leading recovery rate inside this interval remains open here.

## Lower bound: a degree-three vertex can isolate every incident plane

Subtract the baseline trit from each observed trit. For a single edit at x, a probe P responds with difference 2 iff x lies in P and the edit form is nonzero on its direction; otherwise it responds with 0. Thus every potential edited row must occur in at least three queried planes: it needs seven different nonzero binary response patterns for the seven possible nonzero forms, all distinct from unchanged. If a row occurs in just three planes, it uses all seven possible nonzero patterns, including each of its three singleton supports. Two such rows cannot share a probe, since each could give that same singleton.

If a rows have degree three and Q planes are queried, then Q>=3a. Counting all row–plane incidences also gives 4Q>=3a+4(q−a)=4q−a. Hence 13Q>=12q. This holds even if the other stars use two-dimensional quotient images, because each query through the edited row is still a binary test after baseline subtraction.

## Four parallel classes give an explicit decoder

Choose four quotient directions c_1,c_2,c_3,c_4 forming a binary circuit (a basis and its sum). Choose distinct nonzero k_i in K, and a lift w_i of each c_i. Put U_i=span(w_i,k_i). Their pairwise intersections are zero: a common point has quotient in two distinct one-dimensional quotient spaces, hence belongs to K, where the two chosen kernel lines are distinct. Query all q/4 cosets of each U_i, for q queries.

For a nonzero transverse beta, its four circuit evaluations have even parity and are not all zero. Thus at least two of the queried cosets show a changed trit. They have distinct directions U_i and meet exactly in the edited row. The four trits from its four cosets now give beta on the circuit, so determine it uniquely. All zero trits certify unchanged. The algorithm does not claim recovery from two simultaneous edits.

This is a geometric realization of an incidence idea: a circuit ensures the need for two witnesses, and disjoint direction spaces make those witnesses meet in only one address.
