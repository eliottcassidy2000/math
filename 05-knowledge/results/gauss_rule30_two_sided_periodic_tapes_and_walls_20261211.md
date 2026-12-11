# The two-sided fixed tapes and walls of Rule 30 through the eight-clock

The [delayed tournament clock](https://github.com/eliottcassidy2000/math/commit/8a1e85353a240449df0782d6c891757daf80f589) fixes a seed on one spatial side. Dropping that boundary condition changes the answer. Use the same moving-frame map on the whole line,

    F(x)_i = x_i XOR (x_(i−1) OR x_(i−2)).

The complete two-sided census, up to spatial translation, is:

| P | Spatially periodic orbits fixed by F^P | Single-interface orbits fixed by F^P | Total |
|---:|---|---:|---:|
| 1 | zero | 0 | 1 |
| 2 | zero, alternating | 2 | 4 |
| 4 | same as P=2 | 2 | 4 |
| 8 | zero, alternating, period-four pulse, period-four complementary pulse | 10 | 14 |

At P=8 every interface ends in an alternating tail in the increasing i direction. It starts in zero in two cases and in one of the two period-four waves in four cases each. There are no multiple-interface or more irregular tapes at these periods. In particular there really are two-sided eight-clocks, even though the earlier fixed-right-seed analysis has no finite capped end of that size once it exits the small alternating regime.

The new eight-clock consists of ten spatial shift-orbits of exact temporal period eight: two pure traveling waves and eight interfaces. Under the action of F on shift-orbits, the two pure waves are exchanged, and the eight new interfaces make a single 8-cycle. The old zero-to-alternating interface pair is exchanged, and the old pure orbit types are fixed as shift-orbits. These are chronological orbit claims for the moving-frame map, not a claim about the temporal period of the original unmoved row.

## Spatial transfer on the actual local input, not just reachable seeded states

By the triangular form, (F^P x)_i XOR x_i depends only on the 2P preceding bits. For each length-2P word, compute this defect with one output-site bit set to zero. Keep precisely the words with zero defect. A two-sided tape is fixed by F^P if and only if every window of this length is allowed. The graph of overlapping allowed words has vertices of length 2P−1 and one directed edge for each kept word. Reading the low-index bit as the oldest gives the spatial orientation in the table.

The replay lists the strongly connected components. At P=8 there are 35,264 allowed edges before trimming, and exactly 126 vertices on paths from cycles to cycles. The only nontrivial recurrence is on four simple directed cycles of lengths 1,2,4,4. Between different cycles, the only directed corridors run toward the alternating cycle. They are counted with both endpoint windows, so different exit phases are not identified. The period-four-to-alternating corridor lengths in this graph are 12,14,16,18 from the complementary wave and 12,14,15,16 from the pulse. The two zero-to-alternating lengths are 14,16. These lengths depend on the chosen window memory; the resulting spatial shift-orbit types do not.

A bi-infinite path in a finite directed graph has cyclic tails in both directions when every recurrent component is a simple cycle. Here it either stays on one cycle or takes exactly one of the displayed corridors. This gives the complete census and excludes repeated walls. At P=4 the fixed-tape set already contains that at P=2, and both have the same finite list size modulo shift, so the sets coincide. At P=8 every added orbit therefore has actual temporal period eight. For example on the four-site ring the pulse 0001 goes to 0111, then to 1000; the second step is a spatial shift of the original pulse that has order four. The time action on the interface orbits is computed by padding each marked corridor with its actual periodic tails, updating one step, and locating the new exit window and its first recurrent target. Since F uses just two preceding sites, the padded tails determine both infinite sides with no guess about the middle.

Also, on a finite spatial ring of any length w, the number of configurations fixed by F^8 is exactly 1+2[2 divides w]+8[4 divides w], because only the pure cycles close periodically. The interfaces exist only without the periodic spatial wrap.

## Exact replay

```js
function spatial(P){
 const D=1<<(2*P-1),N=2*D,K=D-1, E=Array.from({length:D},()=>[]),R=E.map(()=>[]);
 const F=x=>(x^(x<<1|x<<2))&(2*N-1);
 let edges=0;for(let w=0;w<N;w++){let x=w;for(let t=0;t<P;t++)x=F(x);if(!(x&N)){
  E[w&K].push(w>>1);R[w>>1].push(w&K);edges++;
 }}
 let seen=new Uint8Array(D),order=[];
 for(let i=0;i<D;i++)if(!seen[i]){
  seen[i]=1;let S=[[i,0]];while(S.length){let a=S.at(-1),[u,j]=a;if(j===E[u].length){S.pop();order.push(u);continue;}a[1]++;let v=E[u][j];if(!seen[v]){seen[v]=1;S.push([v,0]);}}
 }
 const id=new Int32Array(D).fill(-1),C=[];
 for(const v of order.reverse())if(id[v]<0){let a=[v];id[v]=C.length;for(let u of a)for(let z of R[u])if(id[z]<0){id[z]=id[v];a.push(z);}C.push(a);}
 let cyc=C.map((a,i)=>a.length>1||E[a[0]].includes(a[0])?i:-1).filter(i=>i>=0);
 const descend=new Set(cyc);
 for(let i of order){let j=id[i];if(descend.has(j))for(let w of E[i])descend.add(id[w]);}
 const ascend=new Set(cyc);
 for(let i of order.reverse()){let j=id[i];if(ascend.has(j))for(let w of R[i])ascend.add(id[w]);}
 const live=C.filter((x,i)=>descend.has(i)&&ascend.has(i));
 const names=new Map(cyc.map((j,i)=>[j,i]));const paths={},segments=[];
 for(let j of cyc)for(let u of C[j]){
  function go(v,d,path){
   if(names.has(id[v])){const k=names.get(j)+">"+names.get(id[v]);const H=paths[k]??(paths[k]={});H[d]=(H[d]??0)+1;segments.push(path);return;}
   for(let w of E[v])if(ascend.has(id[w]))go(w,d+1,path.concat(w));
  }
  for(let v of E[u])if(id[v]!==j&&ascend.has(id[v]))go(v,1,[u,v]);
 }
 const liveCycle=new Set(cyc), pure=cyc.map(i=>[C[i][0]]), labels=[...pure,...segments];
 const key=(p)=>p.length===1?"C"+names.get(id[p[0]]):"W"+p.join(",");
 const phase=new Map(labels.map((p,i)=>[key(p),i]));
 function time(p){
  const witness=p.slice();let a=p[0],b=p.at(-1);
  for(let j=0;j<64;j++){
   a=R[a].find(v=>id[v]===id[a]);b=E[b].find(v=>id[v]===id[b]);
   if(a===undefined||b===undefined)throw Error("cycle orientation");witness.unshift(a);witness.push(b);
  }
  let x=Array.from({length:2*P-1},(_,i)=>(witness[0]>>i)&1);
  for(let j=1;j<witness.length;j++)x.push(witness[j]>>(2*P-2));
  let states=[];let y=x.map((v,j)=>v^(x[j-1]|x[j-2]));for(let j=2;j+2*P-1<=y.length;j++){
   let z=0;for(let i=0;i<2*P-1;i++)z|=y[j+i]<<i;states.push(z);
  }
  let k=0;while(k+1<states.length&&id[states[k]]===id[states[k+1]])k++;
  if(k===states.length-1)return phase.get(key([states[0]]));
  let p2=[states[k]];
  do{p2.push(states[++k]);}while(!liveCycle.has(id[states[k]]));
  return phase.get(key(p2));
 }
 const pi=labels.map(time);
 if(pi.some(x=>x===undefined)||new Set(pi).size!==pi.length)throw Error("time permutation");
 const after=[],used=new Set();
 for(let j=0;j<pi.length;j++)if(!used.has(j)){let C=[j];used.add(j);let k=pi[j];while(k!==j){used.add(k);C.push(k);k=pi[k]}after.push(C);}
 return {P,edges,paths,after,cyc:cyc.map(i=>[C[i].length,C[i].reduce((s,u)=>s+E[u].filter(v=>id[v]===i).length,0),C[i][0].toString(2).padStart(2*P-1,"0")]),live:live.reduce((a,x)=>a+x.length,0)};
}
const expected=[[1,1,0,[1]],[2,6,2,[1,1,2]],[4,14,2,[1,1,2]],[8,126,10,[1,1,2,2,8]]];
for(const [P,live,n,orbitSizes] of expected){
 const x=spatial(P),walls=Object.values(x.paths).reduce((a,b)=>a+Object.values(b).reduce((u,v)=>u+v,0),0);
 if(x.live!==live||walls!==n||JSON.stringify(x.after.map(a=>a.length).sort((a,b)=>a-b))!==JSON.stringify(orbitSizes)
 ||x.cyc.some(([v,e])=>v!==e))throw Error("wall certificate");
 console.log(x);
}
```
