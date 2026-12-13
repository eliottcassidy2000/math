# Exact worst cooling slope over all walls with a zero-run budget

[Littlewood's periodic-wall theorem](https://github.com/eliottcassidy2000/math/commit/18d874e00b108060427c7f2963ebd0f912a3b2c3) fixes one wall before optimizing the binary driver. Here the wall itself can be arbitrary, including nonperiodic or chosen for each starting height. Fix width d and require one wall 1 in every g successive ticks. There is a uniform sharp coefficient
```
max_wall T_d(M;wall) = Λ(d,g) M + O_(d,g)(1),
```
and a periodic wall attains it. This is a local binary-wall theorem, not a proof of a prime wall.

## Finite transfer

For j from 0 through d−1 take a driver parity tape y, j columns in from the wall. The wall condition is that the j-th binary time difference of y has no g consecutive zeros. In past-direction indexing the difference at time t is the XOR over y_(t−k) with k a submask of j; this is just the forward j-th difference at t−j. A directed graph stores the last j driver bits and the trailing wall zero count in {0,…,g−1}. Append either driver bit, compute the wall bit, reject a g-th zero, and charge the appended bit as weight zero or one. Let μ_j be the minimum cycle mean of this graph, computable by [Karp's theorem](https://doi.org/10.1016/0012-365X(78)90011-0). Then Λ=1/min_j μ_j. There is no zero-weight cycle: its periodic driver would be identically zero, so its wall would be zero.

## Proof for actual integer cooling, uniform in the wall

Every driver-parity segment is a walk in its transfer graph after discarding at most j initial ticks for missing past. Removing cycles leaves a path shorter than the state count, so a length-s segment has at least μ_j(s−j−g·2^j) ones. At an actual orange cell follow the larger actual parent backwards. The height pays the other parent's actual value at each step, and the path can approach the wall only d−1 times. Each of the at most d same-column pieces therefore pays at least the matched driver-parity lower bound. The total paid is no more than M−2, proving the uniform upper estimate, even if the wall is not periodic.

Take a minimum cycle in an optimal j graph. Its appended bits repeat periodically, and its successive forward differences give a binary inner strip producing exactly that driver and a periodic legal wall. Put one higher column at height M. Its height decreases by a unit on each driver 1 until it is binary. Thus it takes (M−1)/μ_j+O_(d,g)(1) ticks. This proves sharpness for retirement of the whole strip without assuming an optimizer among periodic walls.

## Small widths, exact cycle means

The rows below list Λ for g=1,…,8. For example, width six and g=2 has slope 5, versus the generic bound slope 7. At g=3 it jumps to the full slope 8 rather than increasing by one.
```
d=3: 2,4,5,6,7,8,9,10
d=5: 4,5,6,8,9,10,11,12
d=6: 4,5,8,9,10,11,12,13
d=7: 4,8,9,10,11,12,13,14
d=9: 8,9,10,11,12,13,14,16
```
These computations are exact rational graph calculations, not a claimed formula for all d and g.

```js
function opt(j,g){
 const n=(1<<j)*g, adj=Array.from({length:n},()=>[]), par=x=>{let t=0;while(x){t^=1;x&=x-1}return t;};
 let H=0;for(let k=0;k<=j;k++)if((k&j)===k)H|=1<<k;
 for(let i=0;i<n;i++)for(let x=0;x<2;x++){let s=((i/g|0)<<1)|x,z=par(H&s)?0:i%g+1;if(z<g)adj[i].push([((s&((1<<j)-1))*g)+z,x]);}
 let ids=Array(n).fill(-1),low=[],stack=[],on=[],cc=[],t=0;
 function dfs(v){ids[v]=low[v]=t++;stack.push(v);on[v]=true;for(const [u] of adj[v]){if(ids[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);}else if(on[u])low[v]=Math.min(low[v],ids[u]);}if(low[v]===ids[v]){let a=[],x;do{x=stack.pop();on[x]=false;a.push(x)}while(x!==v);cc.push(a);}}
 for(let i=0;i<n;i++)if(ids[i]<0)dfs(i);
 let best=[1,1];
 for(const C of cc){if(C.length===1&&!adj[C[0]].some(([x])=>x===C[0]))continue;
  let ind=new Map(C.map((v,i)=>[v,i])),E=C.flatMap((v,i)=>adj[v].filter(([u])=>ind.has(u)).map(([u,w])=>[i,ind.get(u),w])),h=C.length;
  let D=[new Int32Array(h)];for(let k=0;k<h;k++){let z=new Int32Array(h).fill(1e8);for(const[i,u,w]of E)z[u]=Math.min(z[u],D[k][i]+w);D.push(z)}
  for(let i=0;i<h;i++){let x=[0,1];for(let k=0;k<h;k++){let p=D[h][i]-D[k][i],q=h-k;if(p*x[1]>x[0]*q)x=[p,q]}if(x[0]*best[1]<best[0]*x[1])best=x;}
 }
 return best;
}
for(let d of [3,5,6,7,9]){
 let Z=[];for(let g=1;g<=8;g++){let r=0;for(let j=0;j<d;j++){let [a,b]=opt(j,g);r=Math.max(r,b/a)}Z.push(r)}
 console.log(d,Z.join(','));
}
```
