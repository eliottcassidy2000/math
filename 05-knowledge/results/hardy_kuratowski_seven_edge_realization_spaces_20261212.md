# Equal unit-edge capacities, different realization spaces

[Kaczynski's seven-edge result](https://github.com/eliottcassidy2000/math/commit/f631a1c1d807197d717cc5314ffdf3d0aea282a5) fixes the extremal deletion masks in the plane: a three-edge path removed from K5 or a two-edge matching removed from K3,3. For each fixed **labelled** mask, the spaces of injective placements have very different topology. Count only template edges at unit distance, not additional edges within a part of K3,3.

Work modulo translations and **orientation-preserving** rotations by pinning an ordered unit edge to (0,0),(1,0). We account for mirror reflection separately.

## K5: exactly two oriented realizations

The retained graph is one universal vertex joined to a path on the other four. Pin the universal vertex to 0 and one endpoint of that path to 1. All four outer vertices lie on the unit circle. Every edge of their path therefore moves the angle by +π/3 or −π/3. Any change of sign repeats the outer vertex from two steps earlier, forbidden by injectivity. Hence all steps have the same sign. Both signs work and no other unit edges appear. The two oriented realizations are mirrors; they give one class if reflection is allowed.

## K3,3: six chambers, four punctured

In the retained graph identify the unique degree-three vertex in each part, and pin their edge to (0,0),(1,0) respectively. Write the rest of the second part as u,v with |u|=|v|=1, and name them so that the retained neighbors in the first part give the two 4-cycles sharing the pinned edge. Since the two intersections of the unit circles centered at 1 and u are 0 and 1+u, the first part must be 0,1+u,1+v; the second is 1,u,v. Conversely this placement works exactly when:

- u and v both avoid ±1, since +1 repeats the pinned endpoint and −1 makes a nonpinned vertex repeat 0;
- u≠v;
- v≠1+u and u≠1+v.

The last two exclusions give exactly four isolated ordered pairs: (u,v)=(e^(±2πi/3),e^(±πi/3)) with matching signs, and their swaps. No other coincidence is possible. Nor does an unwanted template unit edge arise: given 1+u≠0, the only unit points on the circle centered there at distance one are 1 and u. In particular distinct v is not one of them.

If u,v belong to opposite open semicircles of the parameter circle, the allowed parameters form two open rectangles. If they belong to the same open semicircle, their distinct angles have one of two strict orders. This gives four open triangles, each with precisely one isolated collision point removed. Thus the oriented fixed-mask realization space has **six connected components**: four have the homotopy type of a circle, two are contractible. The reflection quotient has three components, two punctured and one contractible. These configuration-space loops are not the graph's cycle lattice. Equal retained edge counts distinguish neither the rigidity nor the topology of the placement. This is a finite Hadwiger–Nelson dictionary, not a chromatic bound.

## Replay
The analytical parametrization gives the punctures exactly. This integer grid replay separately checks the cross-contact mask and exhibits points in all six chambers using rational unit directions at radius 65.
```js
const r=65,points=[];
for(let x=-r;x<=r;x++)for(let y=-r;y<=r;y++)if(y&&x*x+y*y===r*r)points.push([x,y]);
const cross=(u,v)=>u[0]*v[1]-u[1]*v[0],add=(u,v)=>[u[0]+v[0],u[1]+v[1]];
const dist=(u,v)=>(u[0]-v[0])**2+(u[1]-v[1])**2;
const counts=new Map();let total=0;
for(const u of points)for(const v of points){
 if(u===v)continue;
 const B=[r,0],L=[[0,0],add(B,u),add(B,v)],R=[B,u,v];
 if(new Set([...L,...R].map(String)).size!==6)throw Error('unexpected rational-grid collision');
 const expected=[[1,1,1],[1,1,0],[1,0,1]];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((dist(L[i],R[j])===r*r)!==!!expected[i][j])throw Error('wrong contact');
 const su=Math.sign(u[1]),sv=Math.sign(v[1]);
 const label=[su,sv,su===sv?Math.sign(cross(u,v)):0].join();
 counts.set(label,(counts.get(label)||0)+1);total++;
}
if(counts.size!==6)throw Error('missing chamber');
console.log({total,counts:[...counts.values()].sort((a,b)=>a-b)});
```
