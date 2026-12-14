# An exact overlap budget for Gilbreath dependency cones inside a wedge

The [cap-two run obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4bb80d74920b1ac570b58cd68147e3ede947f0d5/abstract-concepts/gilbreath-cap-two-disjoint-cone-forced-even-runs.md) asks whether all orange dependency cones can be covered by a disjoint family inside a prescribed wedge. Instead of a binary answer, count the minimum duplicated cells, with a cell covered h times charged h−1. There is an exact cut ledger, valid for **any supplied orange set**, not only at cap two. It does not infer where orange cells occur in the prime-gap array.

A cell (x,t) is labeled by its ancestor interval [x,x+t]. An enclosing cone with top interval [a,b] contains precisely the cells whose intervals are contained in [a,b]. For a strict wedge x>c·t, c>0, that cone is allowed exactly when a>c(b−a). Equivalently b≤R(a), with R nondecreasing. The same ledger works for any nondecreasing right wall R, allowing only a at which R(a)≥a.

## Canonical cuts and exact overlap

Delete every requested interval contained in another requested interval. For a finite list, sort the remaining ones as [l_i,r_i], i=1,…,M; both endpoints are strictly increasing. First check each own cone is allowed; if one fails no enclosing allowed cone can exist by monotonicity. Then define F(0)=0, and for j≥1 use
```
F(j) = min_{1≤i≤j, r_j≤R(l_i)}
       [F(i−1) + C_i],
C_1 = 0,
C_i = d_i(d_i+1)/2,  d_i=max(0,r_(i−1)−l_i+1) for i>1.
```
The optimum is F(M). Cut before i means the last group is covered by [l_i,r_j]. Predecessors recover an optimal cover. Once the maximal list is sorted, a sliding minimum yields a linear-time scan: the admissible starts form a suffix of [1,j] whose left end only increases; insert F(i−1)+C_i as i enters and expire earlier candidates.

To see exactness, remove redundant containing relationships among the chosen cones and order them by left endpoint, hence also by right endpoint. The first cone covering request i is nondecreasing in i: every earlier cone has a left endpoint at most l_i, and its earlier failure persists when the requested right endpoint increases. Thus assigning requests makes consecutive groups, and shrinking each cone to the hull of its assigned group preserves admissibility and can only reduce duplicate cover. For the resulting cones, the indices covering any one cell are a consecutive interval. That cell's excess multiplicity is precisely the number of adjacent pairs of covering cones. Two adjacent cones intersect in the cone over their top overlap. At the cut before i the top overlap has exactly d_i sites, independent of the far ends of both groups, giving the triangular charge C_i. This is why a cell shared by three or more cones is not overcounted by pairwise intersections: use *adjacent* pairs only.

## Boundary example and infinite test

On (0,0,0,1,0,2,0) with x>3t, the maximal requests are [4,5] and [5,6]. The single merged hull [4,6] is forbidden, so the cut is forced and costs exactly one duplicated cell. This sharpens the earlier obstruction without changing it: budget zero fails, budget one succeeds. Direct comparison against all subsets of admissible cones confirmed the ledger in 300 small cases with different requested interval banks.

For a one-sided infinite request set and finite R(a), the minimum duplicate cost is the supremum of the finite-prefix optima (possibly infinite), provided every request's own cone is allowed. One inequality is monotonicity. If the supremum is finite B, take optimal finite-prefix covers and pass to a coordinatewise convergent subsequence of their incidence bits, one bit per allowed cone. Each fixed request is covered by only finitely many candidate cones (a≤l and b≤R(a)), so coverage persists in the limit. Every finite partial duplicate bill is preserved along this sequence and is ≤B, hence the whole limiting bill is ≤B. With no finite bound, taking all individual cones gives a cover of infinite duplicate cost. The result accommodates infinite geometric objects without assuming a cap-two prime frontier.

This gives an extra color with a precise meaning: a forced cut has a triangular multiplicity price. It differs from a local height test and from just counting the number of orange cells. The [overlap-first architecture](https://github.com/eliottcassidy2000/abstract-structures/blob/4bb80d74920b1ac570b58cd68147e3ede947f0d5/abstract-concepts/gilbreath-cap-two-disjoint-cone-forced-even-runs.md) at cap two supplies the maximal requests; the new ledger prices a tolerated overlap even when the complete merger cannot fit. Neither establishes the required prime arithmetic or Gilbreath’s conjecture.
