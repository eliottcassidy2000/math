# The three-clock Steiner completion space does not inherit trade connectivity

Take the 62,000 labeled three-clock completions on the same 31 sites from the [three-leaf census](./tournament-31-three-mersenne-leaves-exact-steiner-completion.md). Allow a swap of neighboring steps anywhere in one cyclic rainbow leave, preserving the starting vertex of the two-step segment; leave the other two clocks fixed. Keep the move only when the new triple has a completion. The budget refers to replaced progression triangles within the changed clock, not the additional changes in the mixed fill.

| Maximum single-clock swap cost | Edges | Components by size | Degrees by number of vertices |
| --- | ---: | --- | --- |
| 3 | 59,520 | 2,480 isolated; 14,880 squares | 0: 2,480; 2: 59,520 |
| 15 (all adjacent swaps) | 122,760 | 310 of size 8; 3,720 of size 16 | 3: 2,480; 4: 59,520 |

Thus, even the full single-leave adjacent trade bank leaves 4,030 components. This is different from the [single-clock graph](./littlewood-mersenne-unmarked-seam-holonomy.md), where the full bank is connected. The obstruction here is simultaneous gluing, not free-seam translation within an isolated clock. The result does not exclude paths that swap several clocks at once or temporarily leave the maximal-progression Steiner family.

## Reproduction

Normalize by translating the first clock's step-one start to zero. Build all 13,284,864 normalized triples from the three named unit clocks, and check the 15-edge graph for a triangle partition with a recursive common-neighbor test. The exact 2,000 successes match the prior census. For each successful triple try all fifteen free-seam swaps. Renormalizing a candidate preserves the translation offset as an edge voltage; discarding that voltage would not check the physical components. Finally traverse the 31-fold graph with the offset retained. For cost 3 each nontrivial component has four vertices all of degree two, hence is a square. No affine quotient is used.

```js
const N=31, scales=[1,3,5], nrm=(a)=>(a%31+31)%31;
const leaves=scales.map(a=>{const A=[];const p=(l,r)=>{if(r.length){for(const x of r)p([...l,x],r.filter(y=>x!==y));return;}for(let s=0;s<N;s++){let v=[s];for(let i of l.slice(0,4))v.push(nrm(v.at(-1)+a*2**i));A.push({l,s,v});}};p([0],[1,2,3,4]);return A;});
const maps=leaves.map(L=>new Map(L.map(({l,s},i)=>[l.join()+":"+s,i])));
const adj=new Uint32Array(N);function toggle({v}){for(let i=0;i<5;i++){let a=v[i],b=v[(i+1)%5];adj[a]^=1<<b;adj[b]^=1<<a;}}
function fill(t){if(!t)return true;let best=0,x,y,cap=32;for(let a=0;a<N;a++)for(let w=adj[a]>>>(a+1),b=a+1;w;w>>>=1,b++)if(w&1){let C=adj[a]&adj[b];if(!C)return false;let h=0;for(let u=C;u;u&=u-1)h++;if(h<cap){cap=h;best=C;x=a;y=b;}}
for(let w=best;w;w&=w-1){let z=31-Math.clz32(w&-w);adj[x]^=(1<<y)|(1<<z);adj[y]^=(1<<x)|(1<<z);adj[z]^=(1<<x)|(1<<y);let ok=fill(t-1);adj[x]^=(1<<y)|(1<<z);adj[y]^=(1<<x)|(1<<z);adj[z]^=(1<<x)|(1<<y);if(ok)return true;}return false;}
const good=[];for(let i=0;i<744;i+=31){toggle(leaves[0][i]);for(let j=0;j<744;j++){toggle(leaves[1][j]);for(let k=0;k<744;k++){toggle(leaves[2][k]);if(fill(5))good.push([i,j,k]);toggle(leaves[2][k]);}toggle(leaves[1][j]);}toggle(leaves[0][i]);}
const index=new Map(good.map((x,i)=>[x.join(),i]));
const swaps=leaves.map((L,c)=>L.map(({l,s,v})=>l.map((x,h)=>{let j=(h+1)%5,r=l.slice(h).concat(l.slice(0,h));[r[0],r[1]]=[r[1],r[0]];let k=r.indexOf(0),t=nrm(v[h]+scales[c]*r.slice(0,k).reduce((u,a)=>u+2**a,0));let y=r.slice(k).concat(r.slice(0,k));let delta=Math.abs(x-l[j]),even=delta%2?5-delta:delta;
return [maps[c].get(y.join()+":"+t),2**even-1];})));
const graph=good.map(g=>g.flatMap((j,c)=>swaps[c][j].flatMap(([v,cost])=>{let h=g.slice();h[c]=v;let s=h[0]%31;h=h.map(j=>j-j%31+nrm(j%31-s));let out=index.get(h.join());return out===undefined?[]:[[out,s,cost]];})));
const result={good:good.length};
for(let cap of [3,15]){let seen=new Uint8Array(31*good.length), cc={}, degree={}, edges=0;for(let k=0;k<seen.length;k++){let d=graph[Math.floor(k/31)].filter(e=>e[2]<=cap).length;degree[d]=(degree[d]||0)+1;edges+=d;if(seen[k])continue;let q=[k];seen[k]=1;for(let i=0;i<q.length;i++){let v=q[i],p=Math.floor(v/31),s=v%31;for(const [r,z,w] of graph[p])if(w<=cap){let u=r*31+nrm(s+z);if(!seen[u]){seen[u]=1;q.push(u);}}}cc[q.length]=(cc[q.length]||0)+1;}result[cap]={cc,degree,edges:edges/2};}console.log(JSON.stringify(result));
```
