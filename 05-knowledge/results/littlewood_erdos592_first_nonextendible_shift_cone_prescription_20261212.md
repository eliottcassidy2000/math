# A first incompatible color interface in an actual Darby shift cone

2026-12-12. Complements [Gauss's free-edge MaxCut count](https://github.com/eliottcassidy2000/math/commit/1e5db30c94fff4a7024c822ef122d85437659a58). There the spokes are prescribed first. In the opposite direction, precolor the **link edges** of a cone over the shift graph S_n on pairs ij, 1≤i<j≤n; a link edge joins ij to jk. We ask if the uncolored spokes can be chosen without a monochromatic triangle. The [actual Darby lift](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/05-knowledge/results/littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md) makes all of these cones induced subgraphs of Γ₁.

**Result:** every prescription extends at n≤5, and not at n=6. Exactly 21,096 of the 2^20 total prescriptions at n=6 fail, by the exhaustive replay below. The threshold itself has a short structural proof. This is an interface obstruction, not a Folkman graph or a negative solution of #592.

## Small cases and the six-label obstruction

Write z_u for the color on the spoke at u. A precolored link edge uv of color c forbids just z_u=z_v=c. There are no triangles within the link. Along a path of link edges with arbitrary prescribed colors, at most one assignment to the two endpoint spoke bits is impossible. This follows by composing the two-state relations: if a first path segment omits at most one pair, among its two intermediate choices and the next edge's constraints, an endpoint pair can fail only when both omissions eliminate different intermediate choices. There can be at most one such endpoint pair.

For S_5 the degree-at-least-two core after leaf stripping is the theta graph with three internally disjoint paths from 23 to 34:
```
23–34;   23–35–13–34;   23–12–24–45–34.
```
Each path rules out at most one of the four endpoint assignments; some assignment works simultaneously. Restore the leaves greedily in reverse stripping order. Smaller S_n are induced subgraphs and inherit universal extendibility.

In S_6 prescribe the following two pentagons, with colors listed in cyclic order, then a joining path:
```
12–23–34–45–24–12:   1,0,1,0,1
56–35–13–34–45–56:   0,1,0,1,0
12–25–56:            0,1
```
The only shared edge of the two pentagons is 34–45, consistently prescribed color 1. The first contour forces z_12=0: assuming the repeated incident color 1 at 12 would propagate alternating bits and contradict the final edge. The second forces z_56=1 by the reversed argument. The path then forces z_25 both to be 1 and to be 0. Thus these eleven prescribed link edges already obstruct extension, no matter what colors the other link edges have. The obstruction embeds into every larger shift link. The cone itself is trivially splittable with all spokes one color and all link edges the other, so a bad interface is a strictly different statement.

## Exact replay

For a fixed spoke coloring, equal spokes force the opposite link-edge color, while unequal spokes make the link-edge bit free. Mark the corresponding subcube of link prescriptions; their union is exactly the extendible set.

```js
for(let n=3;n<=6;n++){
  const V=[];for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)V.push([i,j]);
  const E=[];for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++)
    if(V[i][1]===V[j][0])E.push([i,j]);
  const N=1<<E.length, covered=new Uint8Array(N);
  let count=0;
  for(let s=0;s<1<<V.length;s++){
    let free=0,forced=0;
    for(let k=0;k<E.length;k++){
      const [u,v]=E[k], a=(s>>u)&1, b=(s>>v)&1;
      if(a!==b)free|=1<<k;else if(a===0)forced|=1<<k;
    }
    for(let z=free;;z=(z-1)&free){
      const h=z|forced;if(!covered[h]){covered[h]=1;count++;}
      if(z===0)break;
    }
    if(count===N)break;
  }
  if(N-count!==(n===6?21096:0))throw Error([n,N,count]);
  console.log({n,extendible:count,total:N});
}
```
