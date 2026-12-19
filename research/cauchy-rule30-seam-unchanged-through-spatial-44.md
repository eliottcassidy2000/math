# Rule 30 unchanged seams: no new clock word through spatial width 44

Paley’s [transposed overlap scan through 34](https://github.com/eliottcassidy2000/abstract-structures/blob/eaa8d7a8293a02095756b522c56ee98afca4b2ff/abstract-concepts/rule30-unchanged-seams-through-34-all-clocks.md) found the nonzero primitive temporal words 1, 01, 011, 0001 at widths 2, 4, 11, 28. None of widths **35 through 44** adds a word, for *any* finite temporal period. This is the reset-to-reset seam map only, not the Rule 30 fixed-seed center column.

Instead of storing adjacency lists or running strong-component search, use the two possible suffix successors and the two possible prefix predecessors. Repeatedly delete any vertex of in-degree or out-degree zero. A vertex on a directed cycle can never be deleted, because it retains its predecessor and successor on that cycle. The remaining graph can in principle include connectors between different cycles, so the test does not assume that each survivor is recurrent. Here it leaves exactly one vertex, the all-zero length-K word, with its zero self-loop. Every periodic word reads a closed walk in this graph; only the zero loop remains usable. Removing walks that encounter premature reset cannot add any words.

| Width | Allowed windows before pruning |
|---:|---:|
| 35 | 65662 |
| 36 | 131069 |
| 37 | 129139 |
| 38 | 262171 |
| 39 | 266464 |
| 40 | 524261 |
| 41 | 516517 |
| 42 | 1048607 |
| 43 | 1058591 |
| 44 | 2097187 |

The binary word size is K+1=1+floor(d/2) (23 bits at width 44). For each temporal window word x, reverse from (0,x) with (a,b)→(b,(a>>>1) XOR (a OR b)); keep the edge exactly when the first output bits after d steps are x₀ and 0. The replay uses only five packed arrays, linear in the number of vertices. It reproduces the width-34 allowed-edge count as an overlap check.

```js
function clocksFast(d){
 const K=d>>1,N=1<<K,M=N-1;
 const f=new Uint8Array(N),ins=new Uint8Array(N),outs=new Uint8Array(N),dead=new Uint8Array(N),Q=new Uint32Array(N);
 let edges=0;
 for(let x=0;x<2*N;x++){
  let a=0,b=x;
  for(let j=0;j<d;j++){const c=(a>>>1)^(a|b);a=b;b=c;}
  if(((a^x)&1)||(b&1))continue;
  const u=x&M,v=x>>>1,t=x>>>K;
  f[u]|=1<<t;outs[u]++;ins[v]++;edges++;
 }
 let head=0,tail=0;
 function kill(u){if(!dead[u]){dead[u]=1;Q[tail++]=u;}}
 for(let u=0;u<N;u++)if(!ins[u]||!outs[u])kill(u);
 while(head<tail){
  const u=Q[head++],v=u>>>1;
  if(f[u]&1){if(--ins[v]===0)kill(v);}
  if(f[u]&2){if(--ins[v+(N>>>1)]===0)kill(v+(N>>>1));}
  const j=u>>>(K-1),x=(u<<1)&M;
  if(f[x]&(1<<j)){if(--outs[x]===0)kill(x);}
  if(f[x+1]&(1<<j)){if(--outs[x+1]===0)kill(x+1);}
 }
 return {d,edges,remaining:N-tail,zeroRetained:!dead[0],zeroLoop:!!(f[0]&1)};
}
const counts=[65525,65662,131069,129139,262171,266464,524261,516517,1048607,1058591,2097187];
for(let d=34;d<=44;d++){
 const a=clocksFast(d);
 if(a.edges!==counts[d-34]||a.remaining!==1||!a.zeroRetained||!a.zeroLoop)throw Error(JSON.stringify(a));
}
```

Concept transfers: [named local versus global reads](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbb217449d9d2d9efc1a210d47257c568e6ffa4/concepts/local-update-global-read/gilbreath-cap-ten-erasure-hypergraph-through-seven.md) motivates retaining the whole window rather than a scalar output; the older [odd-cycle subset convolution](https://github.com/eliottcassidy2000/math/blob/52ea1bd6d97c1b2c57364c054c3aeb8fcda91b76/04-computation/alpha_full_ssc.py) likewise separates closed witnesses from extensions; and [guarded Fano incidence](https://github.com/eliottcassidy2000/math/blob/c0d47b3f14b2b5a754b8feb4fea4c375edba344b/05-knowledge/results/incidence_attractors_20261028/THEORY.md) separates locally legal incidences from closed behavior. There is no claim that the allowed-window counts alone prove the cycle result.
