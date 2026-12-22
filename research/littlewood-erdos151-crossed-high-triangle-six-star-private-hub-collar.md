# Erdős #151, degree nine: fully crossed triangular collar forces a second three-hub layer

**Restricted physical collar theorem and exact local replays; not full triangle elimination.** This treats the *all-crossed*, no-extra--extra extremal high-triangle collar in the recent twisted frozen-palette obstruction, with maximum degree nine and book cap four. It does not assume that all all-high triangle components have this collar, nor that high-site link edges have high page counts. It is compatible with the subsequent marked-surface caution and the additional five-word triangle obstruction.

## 1. Literal labels and six-star rigidity

Let high vertices be u_i, i in Z/3, with u_i u_j four-page edges. On each high edge ij, the external common-neighbor triple has a doubly regular port r_ij=r_ji and two distinct designated extras x_ij (extra at i, regular at j), x_ji. Each u_i has a ninth neighbor z_i, private to that vertex among the high triangle. For its two incident triples ij,ik the regulars are r_ij,x_ji,r_ik,x_ki. Its reduced external link is exactly the four edges from z_i to those regulars, and the two regulars on each side joined to the opposite extra x_ik or x_ij. There are no other edges in this reduced link. All six spokes from each u into a triple have page count three. These are the scope assumptions; they describe precisely the crossed collar being tested, not all the larger nine-site marked charts.

Delete the high triangle AND the three r ports. They are independent among themselves, so the outside-star assignments at the r ports may be chosen independently (each has at most seven outside neighbors, where every triangle-free frozen link extends). At r_ij the two distinguished pairs are (z_i,x_ik) and (z_j,x_jk); the ends of each pair are nonadjacent. If any possible assignment gives equal colors to either of these two pairs of spokes, choose the common high-star phase to match those two frozen colors and flip the corresponding regular spoke. That makes its high seam freely colorable; take the other two high edges in the opposite color. This is the earlier one-spoke escape, here applied after removing the regular ports.

Otherwise the possible colors on each pair are opposite. At each high vertex, retain the four literal fixed non-r edge colors f and the two variable r orientation bits a. These give 64 local frozen signings. For each compute the entire six-port feasible bank by enumerating its private z bit and all six spoke bits. Glue the three banks with the crossed identification of extras and the three high-edge colors, requiring the internal high triangle NAE. The two actual outside triangles of extras must also be bichromatic: their three literal edge colors are the corresponding bits of f, so discard states violating either.

Out of 147,456 legal frozen-sign triples, exactly 36 fail. Each is a two-word bank on ALL three high sites (local words 27 and 36 with the port convention in the replay); for each fixed triple f there is at most ONE triple of r orientation bits causing failure. Therefore if ANY of the three r outside-star banks contains two distinct assignments to its four named spokes, choose one avoiding the unique bad state. It follows that a residual crossed triangle in a minimum counterexample requires ALL THREE doubly regular sites to have a *singleton* projected outside bank forcing opposite colors in each pair. This is stronger than forcing degree eight or nine or forcing opposite colors alone. Arbitrarily many unnamed extensions of that one bank word do not help.

## 2. Singleton collars force cross incidences

At a regular site r, its six known neighbors are u_i,u_j and the two named private pairs. Pad the remaining at most three neighbors to seven outside sites. Enumerate triangle-free outside links of maximum degree <=4 with the two nonadjacent distinguished pairs of outside degree <=3. Restore u_i,u_j, their connecting edge and their two pairs, and require the resulting nine-site link hostile (edge-bipartization defect >=2 as in the frozen-link atlas). No claimed global realization of every enumerated board is needed; this is a conservative superbank.

There are 289 pair charts, 81,120 frozen signings. Both pairs are forced unequal in 480. In just 56 of those signings the projected four-word bank is actually singleton. The particular extras x_ik,x_jk share u_k and are both regular there; they are nonadjacent. Keeping this physical nonedge gives 80 marked singleton instances (each choice of which endpoint is the extra is counted). In EVERY one the cross incidences z_i--x_jk and z_j--x_ik are present. Thus each z_i in a surviving chart has seven known neighbors: u_i; its four regular ports; and both extras of the opposite high edge jk. This is an induced subgraph of its link, and is more than a mere common-neighbor count.

## 3. A second four-page seam locks those private hubs

The edge u_i z_i has four pages, namely the four regular ports. At z_i's link on the seven known neighbors, u_i is joined to all four regulars. The opposite extras each join two regulars, in a CROSSING 2+2 partition relative to the two original triples at u_i. This follows from the literal crossed collar: x_jk joins r_ij and x_ki, x_kj joins r_ik and x_ji. All other edges among these seven sites are absent by the actual local reduced links. There are at most two further sites, neither adjacent to u_i in this link (the book of u_i z_i is exactly four).

Enumerate all 2^13 potential extra-link edge choices, keep triangle-free max-four hostile links, and test the actual four-port pair bank of z_i and u_i. At u_i the reduced link has two port/private K2,2 squares and the three known interprivate edges, as in the four-port atlas. Of the 66 surviving named completions at z_i, only EIGHT fail the simultaneous two-star reinsertion. All eight have every named port of page count THREE on z_i's side also. They all have the same crossing twin partition, each of the two new private sites joining one opposite-extra pair of regulars; the remaining interprivate edges form the two-edge star/matching or their larger extensions. In a minimum counterexample all three u_i z_i seams must be among these eight. This independently forces page(r_ij,z_i)=page(r_ij,z_j)=3 for every ij.

Now return to the 80 marked singleton-r instances from Section 2 and impose THESE two physical page-three conditions. Exactly eight marked instances remain, all one theta(2,3,3) outside chart. In it z_i and z_j are NONADJACENT. They have a common extra hub h_ij adjacent to r_ij; the two opposite extras x_ik,x_jk have a different common hub l_ij adjacent to r_ij; a third vertex t_ij joins h_ij to l_ij in the length-two arm, and the two length-three arms are precisely the cross pair edges. The three r-port locks therefore cannot coexist with any z_i z_j edge.

The common hub h_ij is exactly the second new private site in z_i's link adjacent to r_ij and x_ki, and likewise in z_j's link adjacent to r_ij and x_kj. In particular h_ij,h_ik are distinct, so the three h sites are pairwise distinct. Each h_ij sees both z_i,z_j and all three r_ij,x_ki,x_kj, with their six cross incidences present: a literal K2,3 in the link of h_ij. Its theta short-path vertex t_ij is also known. Each z_i has nine named neighbors now: u_i, four regular ports, two extras on edge jk, and h_ij,h_ik. Its two interprivate edges h_ij--x_kj and h_ik--x_jk are actually forced (they are incidences in the other z links). The opposite extras are nonadjacent, leaving only the optional cross edge h_ij--h_ik. Thus z_i's root is reduced to the MATCHING or the THREE-EDGE interprivate four-port type, not the arbitrary eight completions.

This converts the twisted frozen triangle defect into a second physical collar, with three pairwise distinct common hubs, not just another bank-size obstruction. What remains is to show these three K2,3 hub links and their t/l locks cannot all survive minimality, or to remove this expanded layer. No existence or nonexistence claim for the remaining abstract charts.

## Archive and peer mechanisms

- [October complement PORT_LAWS](../05-knowledge/results/complement_port_crt_20261028/PORT_LAWS.md): paired branches must share the realized named action, not merely the same fixed-count polynomial. Here a two-star bank is evaluated on the identical physical external triples.
- [October shared-phase hostile support](../05-knowledge/results/shared_phase_threshold_hostile_20261018b.md): a forced quotient can preserve every actual boundary pattern, so the whole projected relation is needed before declaring a phase frozen.
- [October unit triangle product boundary](../05-knowledge/results/unit_triangle_product_boundary_20261013c.md): the first additional physical triangle changes a coloring relation, making named adjacency rather than just frame combinatorics essential.

This extends the twisted-collar and one-spoke-escape discussion, and Parmenides's fourth-vertex degree check, using three simultaneous extra stars, then the actual page counts from the z_i--u_i seams. The [previous six-star theta-lock reduction](littlewood-erdos151-degree-nine-bipartite-four-page-six-star-theta-lock.md) required a global all-bipartite-root hypothesis; this note does NOT use that hypothesis, but instead derives a particular theta lock from named physical page degrees on a restricted high-triangle collar.

## Replays

The three independent JS blocks give (A) triangle bank joining with the actual two outside triangles, (B) the regular-port singleton census, and (C) the private-hub four-port test. The first two use the exact nine-site atlas hostile criterion; no numerical solver verdict enters.

A:
```js

const E=[[0,6],[1,6],[3,6],[4,6],[0,5],[1,5],[3,2],[4,2]];
let local=[];
for(let f=0;f<16;f++)for(let a=0;a<4;a++){
 let r0=a&1,r1=a>>1&1,s=(r0<<0)|((f&1)<<1)|(r1<<2)|((f>>1&1)<<3)|((1-r0)<<4)|((f>>2&1)<<5)|((1-r1)<<6)|((f>>3&1)<<7);
 let words=[];for(let b=0;b<64;b++)if([0,1].some(t=>E.every(([u,v],j)=>{let x=((b|t<<6)>>u)&1,y=((b|t<<6)>>v)&1;return x!==y||x!==(s>>j&1)})))words.push(b);
 local.push({f,a,s,words});
}
function swap(x){return (x&1)|((x&2)<<1)|((x&4)>>1)}
const comp=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>{b=swap(b);return ((a|b)===7?1:0)|((a&b)===0?2:0)}));
function good(L0,L1,L2){
 // local slots 0..2 = next j=i+1, slots 3..5 = prev k=i+2.
 for(let a of L0.words)for(let b of L1.words){
  let m=comp[a&7][b>>3];if(!m)continue;
  for(let c of L2.words){let n=comp[b&7][c>>3],o=comp[c&7][a>>3];if(n&&o&&!(m===n&&n===o&&n!==3))return true;}
 }return false
}
let trials=0,bad=[],badBySize={};
for(let i=0;i<64;i++)for(let j=0;j<64;j++)for(let k=0;k<64;k++){
 let F=[local[i].f,local[j].f,local[k].f];if([2,3].some(b=>F.every(x=>(x>>b&1)===(F[0]>>b&1))))continue; // two oriented extra-triangle edge signs
 trials++;
 if(!good(local[i],local[j],local[k])){bad.push([i,j,k]);let key=[local[i],local[j],local[k]].map(x=>x.words.length).sort((a,b)=>a-b).join(",");badBySize[key]=(badBySize[key]??0)+1;}
}
let F=new Set(bad.map(T=>T.map(i=>local[i].f).join(",")));
if(trials!==147456||bad.length!==36||F.size!==36||bad.some(T=>T.some(i=>local[i].words.join(",")!=="27,36")))throw Error("triangle audit");console.log({trials,bad:bad.length,fixedTriples:F.size,badBySize});
```

B:
```js

function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}
function badsign(A){let E=edges(A),l=1<<E.length,covered=new Uint8Array(l),remaining=l;
 for(let b=0;b<(1<<A.length);b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){if(!covered[fixed|s]){covered[fixed|s]=1;remaining--}if(!s)break}if(!remaining)break}
 return {remaining,covered}}

let L=[[]];for(let n=0;n<7;n++){let M=new Map;for(let A of L)for(let s=0;s<1<<n;s++){if(A.some((a,i)=>(s>>i&1)&&(a&s)))continue;let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s),key=canon(B);if(!M.has(key))M.set(key,B)}L=[...M.values()]}
let graphs=0,charts=0,signTrials=0,fail=0,failCharts=0,examples=[],one=[],bankHist={},classes=new Map();
for(let A of L){if(Math.max(...A.map(pop))>4)continue;graphs++;let E=edges(A),N=1<<E.length,assign=Array.from({length:N},()=>[]);
for(let b=0;b<128;b++){let f=0,g=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)g|=1<<k;else if(!x)f|=1<<k});for(let s=g;;s=(s-1)&g){assign[f|s].push(b);if(!s)break}}
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)if(!(A[a]>>b&1)&&pop(A[a])<=3&&pop(A[b])<=3)for(let c=a+1;c<7;c++)if(c!==b)for(let d=c+1;d<7;d++)if(d!==b&&!(A[c]>>d&1)&&pop(A[c])<=3&&pop(A[d])<=3){
 // nodes of L'_w labeled as the two private port-pairs; all other nodes are extra.
 // no additional constraints; disjoint nonedges.
 let B=A.map((s,i)=>s|((i===a||i===b)?128:0)|((i===c||i===d)?256:0)).concat((1<<a)|(1<<b)|256,(1<<c)|(1<<d)|128);if(cutdef(B)<=1)continue;let bad=0,sign=-1;charts++;
 for(let s=0;s<N;s++){signTrials++;if(assign[s].every(q=>((q>>a^q>>b)&1)&&((q>>c^q>>d)&1))){bad++;sign=s}}
 if(bad){for(let s=0;s<N;s++)if(assign[s].every(q=>((q>>a^q>>b)&1)&&((q>>c^q>>d)&1))){let m=[...new Set(assign[s].map(q=>((q>>a&1)|((q>>b&1)<<1)|((q>>c&1)<<2)|((q>>d&1)<<3))))].sort((i,j)=>i-j);let k=m.join(",");bankHist[k]=(bankHist[k]??0)+1;if(m.length===1){for(let [p,q] of [[a,c],[a,d],[b,c],[b,d]])if(!(A[p]>>q&1)){let key=canon(B);if(!classes.has(key))classes.set(key,{A,E,pairs:[[a,b],[c,d]],s,m,examples:0,deg:B.map(pop)});classes.get(key).examples++;one.push({A,E,pairs:[[a,b],[c,d]],s,m,extras:[p,q]});}}}fail+=bad;failCharts++;if(examples.length<5)examples.push({A,E,pairs:[[a,b],[c,d]],bad,sign,words:assign[sign]})}
}
}
let small=one.filter(o=>{let [p,q]=o.extras,[[a,b],[c,d]]=o.pairs;let z0=p===a?b:a,z1=q===c?d:c;return pop(o.A[z0])===2&&pop(o.A[z1])===2;});
if(fail!==480||failCharts!==32||one.length!==80||one.some(o=>{let[p,q]=o.extras,[[a,b],[c,d]]=o.pairs,z0=p===a?b:a,z1=q===c?d:c;return !(o.A[z0]>>q&1)||!(o.A[z1]>>p&1)})||small.length!==8)throw Error("singleton audit");
let keys=new Set();for(let o of small){let [p,q]=o.extras,[[a,b],[c,d]]=o.pairs,z0=p===a?b:a,z1=q===c?d:c;if(o.A[z0]>>z1&1)throw Error("z-z edge");
let h=(o.A[z0]&o.A[z1]),l=o.A[p]&o.A[q];if(pop(h)!==1||pop(l)!==1||(h&l))throw Error("common hubs");
let u=Math.log2(h),v=Math.log2(l);if(pop(o.A[u]&o.A[v])!==1)throw Error("theta short path");
keys.add(canon(o.A));}
if(keys.size!==1)throw Error("theta type");console.log({graphs,charts,signTrials,fail,failCharts,extraSingleton:one.length,small:small.length,classes:[...classes.values()]});
```

C:
```js

function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}
function badsign(A){let E=edges(A),l=1<<E.length,covered=new Uint8Array(l),remaining=l;
 for(let b=0;b<(1<<A.length);b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){if(!covered[fixed|s]){covered[fixed|s]=1;remaining--}if(!s)break}if(!remaining)break}
 return {remaining,covered}}

function profile(E){let S=new Uint16Array(1<<E.length);for(let b=0;b<256;b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){S[fixed|s]|=1<<(b&15);if(!s)break}}let M=new Map;for(let s=0;s<S.length;s++)if(!M.has(S[s]))M.set(S[s],s);return M}
function badmask(P){let Q=0;for(let q=0;q<16;q++){let ok=true;for(let p=0;p<16;p++)if(P>>p&1&&(!(p&q)||(p|q)===15)){ok=false;break}if(ok)Q|=1<<q}return Q}
const EI=[[0,4],[0,7],[1,4],[1,7],[2,5],[2,6],[3,5],[3,6],[4,5],[4,6],[5,7]];
const I=profile(EI),B=[...I].map(([m,s])=>({m,s,x:badmask(m)}));
const fixed=[[0,4],[3,4],[1,5],[2,5],[0,8],[1,8],[2,8],[3,8]],optional=[];for(let a=6;a<=7;a++)for(let b=0;b<a;b++)optional.push([a,b]);
let count=0,bad=0,surv=[];
for(let m=0;m<1<<optional.length;m++){
 let E=fixed.concat(optional.filter((_,i)=>m>>i&1)),A=Array(9).fill(0);for(let [u,v]of E){A[u]|=1<<v;A[v]|=1<<u}
 if(Math.max(...A.map(pop))>4||E.some(([u,v])=>A[u]&A[v])||cutdef(A)<=1)continue;count++;
 let J=profile(E.filter(([u,v])=>u!==8&&v!==8)),fails=[];
 for(let [q,s] of J)for(let x of B)if((q&x.x)===q)fails.push({q,s,p:x.m,is:x.s});
 if(fails.length){bad++;surv.push({m,A,E,fails:fails.slice(0,2),n:fails.length,types:[...new Set(fails.map(x=>x.q))],min:Math.min(...[...J.keys()].map(pop))});}
}
if(count!==66||bad!==8||surv.some(o=>o.types.join(",")!=="576"||o.A.slice(0,4).some(x=>pop(x)!==3)))throw Error("private hub audit");
console.log({iBank:I.size,count,bad,surv});
```
