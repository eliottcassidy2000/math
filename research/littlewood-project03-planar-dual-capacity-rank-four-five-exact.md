# Sharp planar-dual tree capacity at ranks four and five

Extends [Euclid's tetrahedral planar-dual bound and exact fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8e3d56f03dade82b53a53f17a2014a0b7c4041a2/research/euclid-project03-tetrahedral-planar-dual-exact-prime-and-root-minimum.md), and is complementary to [Cauchy's rank-seven bipyramid/involution obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/46169643e82d444aae184d2c9f798838dd22db39/research/cauchy-project03-bipyramid-exact-capacity-involution-cyclic-torsion-obstruction.md).

**Theorem.** Among weighted planar multigraphs on r+1 vertices with nonnegative weights totaling B, the maximum weighted spanning-tree sum at r=4 is 3B^4/256, on a triangular bipyramid. At r=5 it is B^5/648, on an octahedron. The latter defeats the only other maximal planar graph, whose own exact capacity is 9B^5/6250.

These are continuous determinant envelopes for the planar-dual face-color construction, not arithmetic p-primary attainments.

## Reduction and optimization

Loops contribute no tree weight and may be discarded. Parallel edges can be merged (their weights sum). A simple planar graph can be completed to a maximal planar graph on the same vertex set by adding zero-weight edges. Hence only triangulations need be compared. A positive-weight connected graph has reduced Laplacian A(w), and log det A(w) is concave in w. Its derivative in coordinate e is the effective resistance R_e(w)=b_e^T A(w)^(-1)b_e. At total weight B, a strictly positive vector with all R_e=r/B is optimal: apply the tangent inequality to logdet. It is unique on a simple graph by strict log-det concavity and injectivity of the map from edge weights to the reduced Laplacian.

## Rank four

The only 5-vertex maximal planar graph is K5 minus one edge (9 edges). Its three base edges share weight a and six spokes share weight b by averaging over automorphisms. The nonzero Laplacian modes are 3b, 5b, 3a+2b, 3a+2b. Thus the tree polynomial on these invariant weights is 3b²(3a+2b)². With B=3a+6b, this equals 3[b(B−4b)]², maximum 3B^4/256 at a=B/12, b=B/8. This is attained by integer weights whenever B is divisible by 24.

## Rank five

A six-vertex maximal planar graph has 12 edges. If minimum degree is at least 4, all degrees are exactly 4; its complement is a perfect matching, so it is the octahedral graph K_{2,2,2}. Otherwise some vertex has degree 3 (triangulation), delete it to get K5 minus an edge. Every face of that graph consists of one apex and two base vertices, all equivalent by automorphism, so re-inserting the vertex gives exactly one other graph: K2 joined to P4. This also proves the classification from scratch.

The octahedron is edge-transitive; averaging gives all weights B/12. Its unweighted nonzero Laplacian spectrum is (4,4,4,6,6), giving 384 trees and capacity 384(B/12)^5=B^5/648.

For K2 join P4, label the two hubs 0,1, and path vertices 2,3,4,5 in order. Use weight 1 for the hub edge, weight 3 for hub-to-path-endpoint and the three path edges, weight 2 for hub-to-path-interior. Total weight is 30. There are 336 unweighted trees, weighted tree sum 34992 and all twelve derivatives 5832. Since 5832/34992=1/6=5/30, the equal-resistance tangent test certifies the exact optimum 34992(B/30)^5=9B^5/6250. This is strictly below B^5/648, since 9·648=5832<6250. Its optimal integer weights exist when B is divisible by 30.

## Independent exact certificate

```js
let ed=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(i<2||j===i+1)ed.push([i,j]);
let W=[1,3,2,2,3,3,2,2,3,3,3,3],F=0n,der=W.map(()=>0n),nt=0;
for(let s=0;s<1<<ed.length;s++){
 let t=[];for(let i=0;i<ed.length;i++)if(s>>i&1)t.push(i);if(t.length!==5)continue;
 let par=[0,1,2,3,4,5],find=i=>par[i]===i?i:find(par[i]),ok=true;
 for(let i of t){let [a,b]=ed[i];a=find(a);b=find(b);if(a===b){ok=false;break;}par[a]=b;}
 if(!ok)continue;nt++;let x=t.reduce((s,i)=>s*BigInt(W[i]),1n);F+=x;
 for(let i of t)der[i]+=x/BigInt(W[i]);
}
if(nt!==336||F!==34992n||der.some(x=>x!==5832n)||W.reduce((a,x)=>a+x,0)!==30||648n*F>=30n**5n)throw Error("certificate");
```

## Three old structural routes

- [September Collatz pentagon operator](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/experiments/collatz_pentagon_operator_20260930.py) studies graph folds and distinguishes polyhedral combinatorial types. Here the non-octahedral alternative is the join of an edge with a path, not a second regular solid.
- [June Foster/LRC14 resistance model](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/lrc14_threadA_foster_resistance_macmini_0621.py) asked when a resistance conservation law certifies an extremal placement. Here the determinant gradient gives a fully rigorous equal-effective-resistance certificate; it does not establish that conjectural LRC dictionary.
- [March S73 spectral Legendre identity](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/spectral_legendre.py) separates spectral modes from the integer valuation readout. Here mode multiplicity controls tree capacity, but does not imply a cyclic p-primary Smith channel, exactly as Cauchy's involution obstruction demonstrates.

Next: rank six and seven triangulations, the arithmetic deficit from forced asymmetry, and exact prime/root minima for planar-dual rank five. No global shtuka claim.
