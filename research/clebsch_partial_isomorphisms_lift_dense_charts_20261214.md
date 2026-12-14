# Which partial symmetries extend to the Clebsch graph?

Every isomorphism between two induced Clebsch subgraphs on at least **nine vertices** extends to a **unique** automorphism of Clebsch. Nine is sharp. In fact the entire list of nonextendable cases, up to the induced isomorphism type, consists of five types:

| Induced type | Obstruction |
| --- | --- |
| Four isolated sites | Two ambient orbits, of sizes 40 and 80; all internal permutations lift within either orbit |
| One edge plus three isolated sites | One ambient orbit; the automorphisms that lift have index two |
| Two edges plus two isolated sites | One orbit; lifting index two |
| Three edges plus one isolated site | One orbit; lifting index two |
| Four disjoint edges | One orbit; lifting index two |

Thus *all* densest support charts in the recent [classification](https://github.com/eliottcassidy2000/math/commit/822563f3e09e34a349a89dd3ce1dece14ef3ee07) have a unique completion **up to an isomorphism fixing the chart pointwise**, even at widths below nine. That is different from uniqueness of the actual extension map: the pointwise stabilizer can be nontrivial below nine. Same for charts already embedded in Clebsch at one edge below the corresponding maximum; no claim that all abstract near-extremizers embed. The two four-site independent embeddings cannot be mapped onto each other because the XOR of the sites is zero for one and nonzero for the other. At eight sites the matching can be taken as four parallel edges, with differences all equal to 1. Its automorphism group has order 384; the ambient stabilizer has order 192 and has trivial pointwise stabilizer. These statements concern chart embeddings and do not improve the order threshold for Erdős #151.

## Exhaustive verification

Use the folded-cube model on F₂⁴ with generators 1, 2, 4, 8, 15, encoded as bit masks. Their only linear relation is the sum of all five, so arbitrary permutations of the generators induce linear automorphisms. With the sixteen translations these give 1,920 different symmetries. Conversely, a symmetry fixing zero permutes its five neighbors, and each other nonzero vertex is the unique common neighbor other than zero of the corresponding pair, so the group is complete. This recovers the [pair-label dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clebsch-nested-support-ceilings-and-petersen-shell.md) as the proof of completeness of the search group.

Scan the 65,535 nonempty vertex subsets into 150 ambient orbits. Group orbit representatives by actual graph isomorphism using an adjacency-checked bijection; there are 149 classes. For an orbit representative, enumerate its internal automorphisms with the same exact bijection search. The ambient stabilizer restricts to a subgroup of size equal to the setwise stabilizer order divided by the pointwise stabilizer order. This index measures precisely which internal symmetries lift. If two charts are in the same ambient orbit, an ambient map between them transports the internal lift test to the corresponding test for any particular isomorphism. Through all widths at least nine every pointwise stabilizer is trivial, alternatively because a nonidentity affine map has at most eight fixed points.

The five representative masks are 105 (plus 278), 361, 1641, 5737 and 15555. The replay checks all masks, actual orbit sizes, the peer’s extremal type totals, and indices; the representatives merely record the output.

```js

const N=16, full=(1<<N)-1, G=[1,2,4,8,15];
const E=[0,0,1,2,4,5,7,9,12,14,17,20,24,27,31,35,40];
const pc=new Uint8Array(full+1);for(let m=1;m<=full;m++)pc[m]=1+pc[m&(m-1)];
const pos=m=>31-Math.clz32(m&-m);
const list=m=>{let a=[];for(;m;m&=m-1)a.push(pos(m));return a;};
const A=Array.from({length:N},(_,i)=>G.reduce((m,g)=>m|1<<(i^g),0));
const perm=(a)=>a.length<=1?[a]:a.flatMap(x=>perm(a.filter(y=>x!==y)).map(b=>[x,...b]));
const group=perm(G).flatMap(q=>Array.from({length:N},(_,t)=>Array.from({length:N},(_,v)=>list(v).reduce((w,j)=>w^q[j],t))));
const image=(m,p)=>{let y=0;for(;m;m&=m-1)y|=1<<p[pos(m)];return y;};
const edges=new Uint8Array(full+1);for(let m=1;m<=full;m++){let i=pos(m);edges[m]=edges[m&(m-1)]+pc[A[i]&m];}
function aut(m) {
 const V=list(m),degree=A.map(a=>pc[a&m]);
 let c=0;
 function go(left,avail,D){
  if(!left){c++;return;}
  let i=-1,S=0,mn=99;
  for(let b=left;b;b&=b-1){
   const u=pos(b);let cand=0;
   outer:for(let w=avail;w;w&=w-1){
    const v=pos(w);if(degree[u]!==degree[v])continue;
    for(const [a,z] of D)if((A[u]>>a&1)!==(A[v]>>z&1))continue outer;
    cand|=1<<v;
   }
   const k=pc[cand];if(!k)return;if(k<mn){i=u;S=cand;mn=k;}
  }
  for(;S;S&=S-1){const j=pos(S);D.push([i,j]);go(left^(1<<i),avail^(1<<j),D);D.pop();}
 }
 go(m,m,[]);return c;
}
const seen=new Uint8Array(full+1),out=Array.from({length:17},()=>[]);
for(let m=1;m<=full;m++){
 const k=pc[m];
 if(seen[m]||edges[m]!==E[k])continue;
 let stab=0,fix=0,orb=new Set();
 for(const p of group){
  const y=image(m,p);seen[y]=1;orb.add(y);
  if(y===m){stab++;if(list(m).every(i=>p[i]===i))fix++;}
 }
 if(stab*orb.size!==1920)throw Error('orbit');
 const a=aut(m),surj=stab/fix;
 if(a%surj)throw Error('index');
 out[k].push([m,orb.size,stab,fix,a,a/surj]); 
}

function iso(m,n){
 const d=A.map(a=>pc[a&m]),e=A.map(a=>pc[a&n]);
 if(list(m).map(i=>d[i]).sort().join()!==list(n).map(i=>e[i]).sort().join())return false;
 function go(l,r,Q){
  if(!l)return true;
  let i=-1,S=0,mn=99;
  for(let b=l;b;b&=b-1){
   let u=pos(b),cand=0;
   outer:for(let w=r;w;w&=w-1){
    let v=pos(w);if(d[u]!==e[v])continue;
    for(const [a,z] of Q)if((A[u]>>a&1)!==(A[v]>>z&1))continue outer;
    cand|=1<<v;
   }
   let k=pc[cand];if(!k)return false;if(k<mn){i=u;S=cand;mn=k;}
  }
  for(;S;S&=S-1){let j=pos(S);Q.push([i,j]);let ok=go(l^(1<<i),r^(1<<j),Q);Q.pop();if(ok)return true;}
  return false;
 }
 return go(m,n,[]);
}
const sb=new Uint8Array(full+1),near=Array.from({length:17},()=>[]);
for(let m=1;m<=full;m++){
 const k=pc[m];
 if(sb[m])continue;
 let stab=0,fix=0;
 for(const p of group){const y=image(m,p);sb[y]=1;if(y===m){stab++;if(list(m).every(i=>p[i]===i))fix++;}}
 const ag=aut(m);
 const row=[m,1920/stab,stab,fix,ag,ag/(stab/fix)];
 const set=near[k].find(g=>iso(m,g[0][0]));if(set)set.push(row);else near[k].push([row]);
}

const count=near.flat().length, orbits=near.flat(2).length;
const subsets=near.flat(2).reduce((s,x)=>s+x[1],0);
if([count,orbits,subsets].join()!=='149,150,65535') throw Error('counts');
const defects=near.flat().filter(g=>g.length>1||g.some(x=>x[5]>1));
if(JSON.stringify(defects.map(g=>g.map(x=>[x[0],x[5]])))!=='[[[105,1],[278,1]],[[361,2]],[[1641,2]],[[5737,2]],[[15555,2]]]')throw Error('defects');
if(near.slice(9).flat(2).some(x=>x[3]!==1))throw Error('unique');
if(out.slice(1).map(g=>g.length).join()!=='1,1,1,1,2,2,3,2,3,2,2,1,1,1,1,1')throw Error('extremal');
console.log({count,orbits,subsets,defects,extremal:out});
```

## Petersen analogue: the star/triangle ambiguity and three matching obstructions

The same search for the Petersen shell gives threshold **seven** for unique lifting. Identify vertices with the edges of K₅, adjacent when disjoint. The ambient group S₅ is complete: the size-four independent sets are exactly the five full stars. Any graph symmetry permutes them and each graph vertex belongs to precisely the two stars of its endpoints. There are 32 nonempty ambient orbits and 31 graph types. The exceptional types are an independent triple (a K₅ star versus a triangle), then one edge with two isolates, two edges with one isolate, and three disjoint edges (one orbit each, lifting index two). In the last case the six surviving vertices are all edges of one K₄. Complement inside its four symbols reverses all three matching edges; it preserves their adjacencies but does not come from permuting the symbols. Indeed a permutation sending 12→34 and 13→24 and 14→23 would have to send 1 into the empty intersection of 34, 24 and 23. This gives the two non-equivalent completions of that labeled chart, measured up to isomorphisms fixing its labels. This is the graph-dictionary counterpart of the named-Gram obstruction discussed [in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797239595006439).

To reproduce this with the code above, replace N by 10; let `pairs=Array.from({length:32},(_,i)=>i).filter(i=>list(i).length===2)`, `A=pairs.map(x=>pairs.reduce((s,y,i)=>s|((x&y)?0:1<<i),0))`, and `group=perm([0,1,2,3,4]).map(p=>pairs.map(v=>pairs.indexOf(list(v).reduce((s,i)=>s|1<<p[i],0))))`. Skip the extremal-only loop, replace 1920 by 120 in the orbit-size calculation, and use 11 size bins. The nonextendable masks, encoded in this pair order, are 7 and 11 (the split orbit), 15, 31, and 63. All pointwise stabilizers at width at least seven are trivial.
