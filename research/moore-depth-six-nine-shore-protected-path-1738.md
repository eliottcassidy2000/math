# 1,738 positive ties: nine shores with protected paths, no reserve

Conditional on existence of a degree-57 Moore graph, the farther endpoint admits **1738 positive-distance ties at dyadic depth six**, eight above the unrestricted optimum. Combine [the 1739 independent path-endpoint bank](https://github.com/eliottcassidy2000/math/blob/7bacf4380f5bcd3f2b89d9da6f30636ef251d4f7/research/moore-depth-six-path-cover-independent-endpoint-1739.md) with [Shannon's exact zero-mode result for nine exterior shores](https://github.com/eliottcassidy2000/math/blob/debd346b1c88a5db76c6e8b2b86b69cf03d00ed6/research/shannon-moore-nine-shore-no-hidden-mode-projective-plane.md). The new part is a matching that protects every potentially zero center cut without reserving a complete exterior shore. Additional exterior children do not add tree edges: they just change their parent.

## 1. Basis and a structural singleton bound

Take any nine exterior shores. Shannon shows their branch-contrast bank has zero -8 modes. Thus the remaining 48-shore pruning bank S has 1672−9*55=1177 identifying pins and 2688−1177=1511 deleted leaves. Fix a coordinate pin basis. On the pin graph choose a minimum-cardinality disjoint path cover; among these covers minimize the number a of singletons. Write g for its number of paths. Endpoints of different paths are pairwise nonadjacent (otherwise merge). The full endpoint set of size 2g−a induces a matching plus isolated vertices, with induced average degree at most one. The ambient Moore adjacency has least eigenvalue -8 and degree57 on 3250 vertices, so a subset of size y has induced average degree at least y/50−8. It follows that 2g−a<=450.

A singleton can be adjacent among pins only to the middle of a three-vertex path. Indeed if it is adjacent to an endpoint one can merge, reducing the number of paths. If it is adjacent to an internal vertex of a path with at least four vertices, detach a tail of length at least two from that vertex, and connect the singleton to the remaining path. This leaves the number of paths unchanged but reduces the singleton count by one. Let h be the number of possible three-vertex middle vertices; h<=g−a<=(450−a)/2.

Let X be the singleton set. In the full 57-shore leaf graph its adjacency output has squared norm at most 56a+(47/48)a² (same-shore codegree zero, different-shore codegree at most one, independence, and Cauchy across the 48 shores). Within the selected 48 shores the output is supported only on the 1511 deleted labels and the h possible middle labels, with total count 47a. In the nine exterior shores the total is 9a on 504 labels. Cauchy therefore yields, for a>0,

    47²/(1511+h)+81/504 <=56/a+47/48.

Using h<=(450-a)/2, the left lower bound 47²/(1736-a/2)+81/504 is increasing in a, while the right side decreases; already at a=113 the former is 1.475986... and the latter 1.474741.... Thus a<=112, and g<=(450+112)/2=281.

## 2. Match ordinary tails and protection children together

For each path arbitrarily choose one endpoint as child port and the other as its attachment to the original center. Each path requests one distinct child leaf from the nine exterior shores, adjacent to its port. For each selected center receiving exactly nine attached paths, add **one extra request**: its child may be adjacent to any of the nine ports, or, if at least one of those nine paths is nonsingleton, to one chosen opposite endpoint of such a path. This extra child is attached to the corresponding pin. These are precisely the centers that otherwise could have a zero cut, by receiving exactly one child from each of nine exterior shores.

Here is Hall for the enlarged request bank. Given a subset of requests, form U from the requested ordinary ports and all nine ports of each requested extra group, plus one opposite endpoint for every requested extra group with a nonsingleton path. Set s=|U|, l=number of requested all-singleton extra groups, and e=number of edges induced on U. Different paths' endpoints do not touch; U induces only a matching between selected opposite endpoints and their own ports. Thus e is at most the number of added opposite endpoints. There are at most floor(112/9)=12 all-singleton groups. The number of requests is at most s+l, and
    s<=281+floor(281/9)=312,
    0<=l<=12, 9l<=s, 0<=10e<=s−9l.

Write x=1_U, and z=M x in the full leaf graph, where M is its adjacency. The girth and branch matching give
    ||z||² =56s+s²−sum_i a_i²−2e <=56s+(47/48)s²−2e
with a_i the counts in the 48 selected shores. On U itself z has sum and squared norm 2e (its graph is a matching). On the rest of the selected shores the sum is 47s−2e; there are 2688−s labels. Subtraction and Cauchy-Schwarz bound the squared output on the nine exterior shores by s D, where

    D=56+(47/48)s−4e/s−(47s−2e)²/[s(2688−s)].

The output sum there is 9s, so the neighborhood has at least 81s/D sites. For every integer triple in the displayed finite ranges, 81s/D >=s+l. This can be checked directly with exact integers, 46034 cases, minimum positive numerator 3204143:

```js
let count=0,min=null;
for(let s=1n;s<=312n;s++)
for(let l=0n;l<=12n&&9n*l<=s;l++)
for(let e=0n;10n*e<=s-9n*l;e++){
  let D=(2688n-s)*(2688n*s+47n*s*s-192n*e)
        -48n*(47n*s-2n*e)**2n;
  let gap=81n*48n*s*s*(2688n-s)-(s+l)*D;
  if(gap<0n)throw Error([s,l,e]);
  count++; if(min===null||gap<min)min=gap;
}
if(count!==46034||min!==3204143n)throw Error("check");
```

Hence Hall matches all ordinary and all extra requests to distinct exterior leaves. Every selected center has a number of attached outside leaves *different from nine*: those with nine paths get ten children, and the others are unchanged. No complete reserve is required.

## 3. The flow register explicitly checks every new cut

The -8 flows vanishing on deleted labels vanish on the identifying pins as well (orthogonality to the supported +7 modes gives the invertible pin evaluation). One may exhibit an entire nine-dimensional such flow family: assign arbitrary leaf values l_j constant on each exterior shore j, all pruning leaves zero, root value 8 sum_j l_j, every selected center value -sum_j l_j and each exterior center value -sum_j l_j -7 l_j. The Moore branch matchings verify the -8 eigen-equation at every vertex. The independent l_j are the nine exterior directions.

Reparent all pin paths as in the 1739 construction, and attach the extra matched children at their permitted pins. The retained vertex set and tree size are unchanged. Each pin-tail cut contains at least its ordinary exterior child and possibly an extra child; since the l_j are independent, this nonnegative nonempty combination is not the zero functional. Every exterior leaf edge is similarly nonzero. A selected-center cut has coefficient vector (-1,...,-1)+the counts of moved children in each exterior shore, whose total cannot be nine by construction. An exterior-center cut contains its own center and the un-reparented leaves in that shore; the coefficients on all other exterior directions are -1, hence nonzero. Thus every cut functional on the permitted flow space is nonzero. Choose a rational generic l, orient the tree edges by their cut-flow sign, and use their absolute weights in the common-displacement positive tie sum. The adjacent projector relations each have mass63 and direct depth-six padding. The spanning rank proof depends only on the deleted independent projector columns and any spanning tree on the retained vertices, so remains valid.

The count is

    3249−48*56+1177=1738.

This fixes the zero-center obstruction without the reserve shore or an extra tie. The result is still conditional on Moore-57, and reaching the unrestricted optimum 1730 at depth six remains open.
