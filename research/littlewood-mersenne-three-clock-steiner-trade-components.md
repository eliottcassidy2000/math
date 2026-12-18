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

## Simultaneous swaps do not restore connectivity

Now allow at most one free-seam adjacent swap per clock, applied simultaneously to any subset of the clocks. There is no requirement that intermediate triples admit a fill. With at most two clocks moving, budgets 6, 15 and 18 do not merge more components than their single-clock counterparts; at 18 the new edges do increase degrees. At 30 the histogram becomes **310 of size 8, 2,790 of size 16, and 31 of size 480**. Allowing all three clocks to move at once, even at the maximum total price 45, leaves that same histogram: **3,131 components**. Since the smaller graph is a subgraph and both component counts agree, the three-clock jumps only add shortcuts within components and never merge them. The 45 graph has 251,410 edges, versus 246,450 for the two-clock 30 graph. This does not cover multiple simultaneous changes within one clock.

To reproduce the paired and tripled graphs, replace the code from `const result=` onward by the appropriate suffix below. An edge is admitted exactly when the normalized target triple is in the census; the voltage update is unchanged.

```js
const paired=good.map(g=>{let res=[];for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(const [j,x] of swaps[a][g[a]])for(const [k,y] of swaps[b][g[b]]){let h=g.slice();h[a]=j;h[b]=k;let z=h[0]%31;h=h.map(j=>j-j%31+nrm(j%31-z));let out=index.get(h.join());if(out!==undefined)res.push([out,z,x+y]);}return res;});
const tripled=good.map(g=>{let out=[];for(let [a,x] of swaps[0][g[0]])for(let [b,y] of swaps[1][g[1]])for(let [c,w] of swaps[2][g[2]]){let s=a%31;let h=[a,b,c].map(j=>j-j%31+nrm(j%31-s));let k=index.get(h.join());if(k!==undefined)out.push([k,s,x+y+w]);}return out;});
const result={good:good.length};
for(let cap of [9,21,33,45]){let use=graph.map((e,i)=>{let ds=new Map();for(let [a,b,c] of e.concat(paired[i],tripled[i]))if(c<=cap){let k=a*31+b;if(!ds.has(k)||ds.get(k)>c)ds.set(k,c);}return [...ds].map(([k,c])=>[Math.floor(k/31),k%31,c]);});let seen=new Uint8Array(31*good.length), cc={}, degree={}, edges=0;for(let k=0;k<seen.length;k++){let d=use[Math.floor(k/31)].length;degree[d]=(degree[d]||0)+1;edges+=d;if(seen[k])continue;let q=[k];seen[k]=1;for(let i=0;i<q.length;i++){let v=q[i],p=Math.floor(v/31),s=v%31;for(const [r,z,w] of use[p]){let u=r*31+nrm(s+z);if(!seen[u]){seen[u]=1;q.push(u);}}}cc[q.length]=(cc[q.length]||0)+1;}result[cap]={cc,degree,edges:edges/2};}console.log(JSON.stringify(result));
```

For the two-clock replay, remove `tripled[i]` from the `concat` and use caps `[6,15,18,30]`.
