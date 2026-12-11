# The conditional Moore switch frontier drops to eight clean pair types

In the **six-unit-high, 289-switch Gewirtz matching-bank model**, nine distinct clean pair types are impossible. The [ten-pair exclusion](https://github.com/eliottcassidy2000/math/commit/ac685b8a8d702bccc83dd06567003dd927477cc6) therefore sharpens to **at most eight**. This does not exclude eight or fewer in this profile, the other five-high profile, or an unrestricted degree-57 Moore graph.

The new constraint is local: **a low with defect cannot spend the same high-incidence budget on arbitrary neighbors and on chosen clean pair anchors.** Each such anchor costs two high incidences, not one. The argument also handles the disconnected and bipartite nine-edge graphs where the old full-rank transfer argument is unavailable.

## Census and the two rank-deficient seams

Use the [anchor identities and notation](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd): B has blocks H,P,L; the integer defect Z has blocks Z_H,R,F; a is all ones on the six high vertices and zero on the 50 lows. Here the relevant identities, also given in the [original commutator proof](https://github.com/eliottcassidy2000/math/commit/4dc4fb29fb641b0bbf0f5e23f6acb101736b0bb6), are Z=(B²+2B−8I−2J_all)/3, R1+F1=P1, and [B,Z]=2(1aᵀ−a1ᵀ). An anchor y_e is one chosen physical clean low for each clean high pair e; J is the clean-pair graph. An anchor forbids its high edge in H and cannot share a high with a low neighbor.

The 5,005 labeled nine-edge graphs split into 60 disconnected (a K5 minus one edge and an isolated vertex), 10 bipartite (K3,3), and 4,935 connected nonbipartite. On the latter graphs the existing symmetric half-integral transfer applies, R_C=P_C T on clean rows and T1=1. Every clean pair gives T_ii+T_ji=0, so the diagonal is constant. In each column the sum of entries on a J edge is an integer between 0 and 2, and is zero if that edge contains the column index. An odd walk of length at most nine bounds |2T_ii|≤18. Enumerating columns and enforcing symmetry and row sums yields 3,330 feasible labeled graphs, in 11 isomorphism shapes, with 4,200 integral and 3,300 half-integral labeled matrices (15 and 12, respectively, on one representative of each shape). All half-integral matrices have form T=J_all/2−diag(J₂,J₂,J₂), with the blocks from a perfect matching missing from J.

**Disconnected.** Restrict initially to the five nonisolated highs. Their unsigned pair rows span that space, giving a symmetric half-integral 5×5 transfer by the usual commutator. On an edge the off-diagonal equals minus the common diagonal d. Two of the three universal highs form a J edge and have read −2d in all three other nonisolated columns. Nonnegativity and total read 2 force d=0. The only possibly nonzero off-diagonal entry is t on the missing edge, where t=0,1,2. Extend symmetrically to the isolated coordinate by setting T_(i,isolated)=1−Σ_(j nonisolated)T_ij, and set its diagonal to make its row sum one. The isolated read of each selected anchor is forced by its total read 2. Thus these three explicit integral matrices implement all relevant anchor reads and satisfy T1=1.

**Bipartite.** Let the parts be A and B and index the chosen anchors by (i,j) in A×B. On the A-side read, write X_j(i,k)=R_((i,j),k); on the B-side write Y_i(j,l)=R_((i,j),l). Entries at the occupied highs vanish. The clean-pair commutator for two anchors sharing a high makes each X_j and each Y_i symmetric. For disjoint endpoints it says X_j(i,k)−X_l(i,k)=Y_k(j,l)−Y_i(j,l). Interchanging i,k negates only the right side, so both sides vanish. The read on each part thus has a common symmetric matrix independent of the opposite endpoint. Their two row sums u,v are constant with u+v=2. Each symmetric integer matrix is on three vertices with zero diagonal, so 3u and 3v are even. Up to exchanging parts, the only read is T=diag(J₃−I₃,0). Here T1=1+z, with z equal to +1 on A and −1 on B. Every selected pair annihilates z, which is sufficient for the diagonal test below.

## All half-integral cases fail

In the half-integral case any clean type has even size. A clean low x has 3R_(x,i)=deg_(H[P_x])(i) at every occupied i, since no low neighbor can share that high. A same-part pair gives a negative read. A clean four-type with part counts (2,1,1) would require both lone highs to have internal degree three, needing at least five cross edges of H. There are at most three missing cross edges of J. Size six would need nine high edges, while there are only six available. Thus the nonremote clean types are only cross pairs or unions of two full parts.

For anchor {i,j} avoiding a third part C, it sees 1 unit of R at both highs of C. The rectangular identity LP=3R−PH−2P+2J_all shows that at least
```text
max(0, 2 − deg_H(i,C) − deg_H(j,C))
```
of its eight low neighbors see both highs of C. They are unclean: their type avoids i,j, and the allowed clean types containing both C would have to contain another full part.

*If there is no singleton*, every unclean low of type size k has low neighbors of size at least two (remote lows cannot neighbor an unclean low by the clean-column commutator). Therefore 2(10−k)≤k+12−h−3ell, where h is the sum of high degrees over its type and ell≥1 its low defect row sum. Such an unclean low has k≥4; if k=4, then h≤1. Every forced neighbor above therefore has exactly type e^c, which has four highs. Different anchor types require different physical pools of these quad lows. The replay tests each of the 768 possibilities for representative half-integral T and H. In all of them either a forced quad violates h≤1, or the selected anchors and forced quads exceed the available 13−deg_H(i) low incidences at some high i.

*If there is a singleton*, all singletons are unclean. Its low defect is one, and the rectangular row sum forces at least eight singleton neighbors and at most one nonsingleton neighbor. As in the [twelve-pair bound](https://github.com/eliottcassidy2000/math/commit/5d1259a), their induced graph is triangle-free, and a singleton pair can have at most two common low neighbors or at most five if it carries F=1. The latter pairs are a matching. If N>0 is the singleton count, counting centered wedges yields 28N≤N(N−15/2), so N≥36. With nine anchors this leaves at most five unclean nonsingletons; each has ell≤floor((2k+2)/3)≤4.

A singleton in part A with a singleton F-mate forces that mate to be adjacent to **every** selected anchor between the other two parts: its defect read is 1 exactly at those anchors. The mate has space for only one nonsingleton neighbor. Hence both singleton mates must lie in a part whose opposite pair block has at most one J edge. With nine edges and four possible per block, the only exception is the distribution (1,4,4), and only the third part is eligible. Every singleton with a singleton F-mate must then be adjacent to the *same* one selected anchor, so at most eight do. At least 28 singletons still need nonsingleton mates, exceeding the maximum five times four. This rules out the whole singleton case.

## All integral cases fail by an exact local screen

For an unclean low x, let k=|P_x|, h=Σ_(i in P_x)deg_H(i), ell=F_x1, D=P_xT−R_x, and S the subset of chosen anchors adjacent to x. Each anchor read D·1_e equals (FL e_(y_e))_x. The prior [local support relaxation](https://github.com/eliottcassidy2000/math/commit/1282dd8b16859a07b8728956e0ba7e45ae73858d) enforces nonnegative integral reads at most ell, the per-high rectangular caps, and reciprocal compatibility of the signatures of F-mates. It allows unlimited reuse of relaxed types, so deleting a locally incompatible state cannot delete a realized one.

The new inequality is
```text
|S| ≤ 2k + 2 − h − 3ell.
```
Indeed LP1 counts high incidences over the 10−k low neighbors. None can be remote, so each costs at least one; the distinct chosen anchors in S each cost one more. On the other hand the rectangular row sum is LP1=k+12−h−3ell. No assumption about singleton existence is used.

For each surviving putative F pair, reserve its partner signature on both sides and test the remaining multisets. This records which anchors could have nonzero F between two of their low neighbors. For selected y_e the clean diagonal quadratic is
```text
e_y^T L F L e_y =
P_y (Z_H + 3T² − HT − TH − 2T) P_y^T .
```
For the bipartite T, substitution in the low/high commutator leaves an extra term 2(1ᵀT−1ᵀ)P_yᵀ=2zᵀP_yᵀ=0, so exactly the same diagonal identity applies. Since P_yTP_yᵀ=0, and Z_H has unit diagonal and nonnegative off-diagonal, the lower bound for that anchor is 2+3||P_yT||²−2P_yHTP_yᵀ. Every one of **1,216** enumerated choices of representative integral T and subgraph H of the complement fails a positive diagonal bound after the new local cap. This includes the three disconnected transfers and the bipartite transfer. Thus no nine-edge branch remains.

The extra anchor charge uses the same distinction between a physical witness and a nominal type as the [archived rooted incidence checks](https://github.com/eliottcassidy2000/math/commit/a00de8dcfb72022958c6e18411c301840740f122). It is not a bound on arbitrary adjacency matrices.

## Standalone exact replay

All numbers are integers (stored transfer matrices are doubled). The replay generates the graphs and matrices before checking the two branch exclusions.

```js
// Exhaustive ten-anchor replay, with all values integral.
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const edge=(i,j)=>E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
function census(){// Exhaustive ten-anchor replay, with all values integral.
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const edge=(i,j)=>E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
const out=[];let graphs=0,passing=0,matrices=0,disconnected=0,bipartite=0;
for(let mask=0;mask<32768;mask++)if(pop(mask)===9){
 graphs++;
 const J=Array.from({length:6},()=>[]);
 for(let b=0;b<15;b++)if(mask>>b&1){const [i,j]=E[b];J[i].push(j);J[j].push(i);}
 const visited=new Set([0]);for(const i of visited)for(const j of J[i])visited.add(j);if(visited.size!==6){disconnected++;continue;}const color=Array(6).fill(-1), queue=[0];color[0]=0;let odd=false;for(const i of queue)for(const j of J[i]){if(color[j]<0){queue.push(j);color[j]=1-color[i];}else if(color[j]===color[i])odd=true;}if(!odd){bipartite++;continue;}const orders=[];
 for(let c=0;c<6;c++){
  const o=[c];while(o.length<6){
   const j=[0,1,2,3,4,5].filter(x=>!o.includes(x)).sort((x,y)=>
    J[y].filter(l=>o.includes(l)).length-J[x].filter(l=>o.includes(l)).length)[0];
   o.push(j);
  }
  orders.push(o.map((j,i)=>[j,J[j].filter(l=>o.indexOf(l)<i)]));
 }
 let count=0;
 for(let d=-18;d<=18;d++){
  const cols=[];
  for(let c=0;c<6;c++){
   const v=Array(6).fill(0),opts=[];v[c]=d;
   function go(i,sum){
    if(i===6){if(sum===2)opts.push(v.slice());return;}
    const [j,X]=orders[c][i],b=X[0];
    for(let t=0;t<=(b===c?0:2);t++){
     const z=2*t-v[b];
     if(X.some(l=>z+v[l]<0||z+v[l]>2*(l===c?0:2)))continue;
     v[j]=z;go(i+1,sum+z);
    }
   }
   go(1,d);if(!opts.length)break;cols.push(opts);
  }
  if(cols.length<6)continue;
  const seq=[0,1,2,3,4,5].sort((i,j)=>cols[i].length-cols[j].length),V=[];
  function sym(i){
   if(i===6){
    out.push({mask,V:V.map(v=>v.slice()),d});count++;return;
   }
   const j=seq[i];for(const v of cols[j])if(seq.slice(0,i).every(k=>v[k]===V[k][j])){V[j]=v;sym(i+1);}
  }
  sym(0);
 }
 
 if(count)passing++;matrices+=count;
}

function perms(a){if(!a.length)return [[]];return a.flatMap((x,j)=>perms(a.filter((_,i)=>i!==j)).map(y=>[x,...y]));}
const pi=perms([0,1,2,3,4,5]).map(p=>E.map(([i,j])=>edge(p[i],p[j])));
const kind=new Map, reps=new Map;
for(const x of out){
 if(!kind.has(x.mask))kind.set(x.mask,Math.min(...pi.map(p=>p.reduce((v,j,i)=>v|((x.mask>>j&1)<<i),0))));
 const m=kind.get(x.mask);
 if(!reps.has(m))reps.set(m,{graphs:new Set(),all:0,diag:{},forms:[]});
 const G=reps.get(m);G.graphs.add(x.mask);G.all++;G.diag[x.d]=(G.diag[x.d]??0)+1;
 if(x.mask===m)G.forms.push([x.d,x.V]);
}
return {graphs,disconnected,bipartite,passing,matrices,reps:[...reps].map(([m,G])=>[m,G.graphs.size,G.all,G.diag,G.forms]).sort((x,y)=>x[0]-y[0])};
}
function screen(x,Hm){
 const J=E.filter((_,i)=>x.mask>>i&1).map(([a,b])=>(1<<a)|(1<<b));
 const powers=J.map((_,i)=>8**i),nn=1<<J.length;
 const code=Array.from({length:nn},(_,s)=>J.reduce((a,_,i)=>a+(s>>i&1)*powers[i],0));
 const H=Array(6).fill(0);
 E.forEach(([a,b],i)=>{if(Hm>>i&1){H[a]|=1<<b;H[b]|=1<<a;}});
 const T=x.V,gens=[];
 function product(P){return T.map((_,i)=>T.reduce((s,row,j)=>s+((P>>j&1)?row[i]:0),0));}
 for(let P=1;P<64;P++){
  const k=pop(P),Q=product(P),allowed=J.reduce((a,e,j)=>a|((e&P)?0:1<<j),0);
  const h=H.reduce((s,B,j)=>s+((P>>j&1)?pop(B):0),0),R=[];
  function gen(i,rem,l){
   if(i<5){for(let a=0;a<=rem;a++){R[i]=a;gen(i+1,rem-a,l)}return;}
   R[i]=rem;
   const D=Q.map((v,j)=>v-2*R[j]),a=J.map(e=>D.reduce((s,d,j)=>s+((e>>j&1)?d:0),0)/2);
   if(a.some(q=>q<0||q>l||!Number.isInteger(q)))return;
   const c=a.reduce((s,d,i)=>s+d*powers[i],0),pos=a.reduce((s,d,i)=>s|(d?1<<i:0),0);
   const cap=R.map((v,i)=>3*v-pop(H[i]&P)+2-2*(P>>i&1));if(cap.some(v=>v<0))return;
   for(let S=allowed;;S=(S-1)&allowed){
    if(pop(S)<=2*k+2-h-3*l&&cap.every((v,i)=>J.reduce((s,e,j)=>s+((S>>j&1)&&(e>>i&1)?1:0),0)<=v))
     gens.push({P,S,l,pos,c,R:R.slice(),D:D.map(v=>v/2)});
    if(!S)break;
   }
  }
  for(let l=1;l<=Math.min(k,Math.floor((2*k+2-h)/3));l++)gen(0,k-l,l);
 }
 function test(X){
  const by=new Map;
  for(const x of X){if(!by.has(x.S))by.set(x.S,new Set);by.get(x.S).add(x.pos);}
  return X.map(x=>{
   const options=[];
   for(let m=x.pos;;m=(m-1)&x.pos){
    if(by.has(m)&&[...by.get(m)].some(z=>(z&x.S)===x.S))options.push(m);
    if(!m)break;
   }
   const memo=new Map;
   function fill(l,c){
    if(!l)return !c;if(!c)return options.includes(0);
    const key=8*c+l;if(memo.has(key))return memo.get(key);
    let m=0;for(let i=0;i<J.length;i++)if(Math.floor(c/powers[i])%8)m|=1<<i;
    const b=m&-m;
    for(const s of options)if((s&b)&&(s&m)===s&&fill(l-1,c-code[s])){memo.set(key,true);return true;}
    memo.set(key,false);return false;
   }
   return {fits:fill(x.l,x.c),mate:new Set(options.filter(s=>fill(x.l-1,x.c-code[s])))};
  });
 }
 let X=gens,F;
 for(;;){F=test(X);let next=X.filter((_,i)=>F[i].fits);if(next.length===X.length)break;X=next;}
 const hit=J.map(()=>0);
 for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++)
  if(F[i].mate.has(X[j].S)&&F[j].mate.has(X[i].S))for(let e=0;e<J.length;e++)if(X[i].S>>e&1)hit[e]|=X[j].S;
 const diag=J.every((e,k)=>{
  if(hit[k]>>k&1)return true;
  const q=product(e).map(v=>v/2);
  let cross=0;for(let i=0;i<6;i++)if(e>>i&1)for(let j=0;j<6;j++)if(H[i]>>j&1)cross+=q[j];
  return 2+3*q.reduce((s,v)=>s+v*v,0)-2*cross<=0;
 });

 return diag;
}

function halfCheck(data){const groups=[];
for(const [m,V] of data)if(V[0][0]===-1){
 const partner=V.map((v,i)=>v.findIndex((w,j)=>j!==i&&w===-1));
 const parts=[];for(let i=0;i<6;i++)if(i<partner[i])parts.push((1<<i)|(1<<partner[i]));
 const J=E.filter((_,i)=>m>>i&1),C=32767^m;
 const keep=[[],[]];
 for(let Hm=C;;Hm=(Hm-1)&C){
  const H=Array(6).fill(0),deg=Array(6).fill(0);
  E.forEach(([i,j],b)=>{if(Hm>>b&1){H[i]|=1<<j;H[j]|=1<<i;deg[i]++;deg[j]++;}});
  let slot=0,physical=9,bad=false;const per=Array(6).fill(0);
  for(const C of parts){
   let fc=0;
   for(const [i,j] of J)if(!((1<<i|1<<j)&C)){
    const Hc=pop(H[i]&C)+pop(H[j]&C),r=Math.max(0,2-Hc),Q=C|1<<partner[i]|1<<partner[j];
    const h=deg.reduce((a,x,z)=>a+(Q>>z&1)*x,0);
    if(r&&h>1)bad=true;
    for(let z=0;z<6;z++)per[z]+=r*(Q>>z&1)+((1<<i|1<<j)>>z&1);
    physical+=r;fc=Math.max(fc,r);
   }slot+=fc;
  }
  if(slot<6)keep[0].push(Hm);
  if(!bad&&physical<=50&&per.every((c,i)=>c<=13-deg[i]))keep[1].push(Hm);
  if(!Hm)break;
 }
 groups.push([m,partner,keep.map(a=>a.length),keep]);
}
return groups;}

const result=census();
if([result.graphs,result.disconnected,result.bipartite,result.passing,result.matrices].join()!=="5005,60,10,3330,7500")throw Error("census totals");
const table=[[1022,90,360,180],[1783,360,360,0],[1789,360,720,360],[1915,120,240,120],[1917,720,1440,720],[2013,180,180,0],[2014,360,720,360],[5943,360,1080,360],[5949,360,1440,720],[6010,360,720,360],[7100,60,240,120]];
if(JSON.stringify(result.reps.map(([m,g,a,h])=>[m,g,a,h["-1"]??0]))!==JSON.stringify(table))throw Error("graph shapes");
const data=result.reps.flatMap(([m,,,,F])=>F.map(([d,V])=>{
 if(![0,-1].includes(d))throw Error("diagonal");
 return [m,V];
}));
if(data.length!==27)throw Error("transfers");
for(const [m,V] of data)if(V[0][0]<0){
 const partner=V.map((r,i)=>r.findIndex((x,j)=>x===-1&&i!==j));
 if(partner.some((p,i)=>p<0||partner[p]!==i||(m>>edge(i,p)&1)))throw Error("half matching");
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(V[i][j]!==((i===j||j===partner[i])?-1:1))throw Error("half form");
}
const half=halfCheck(data);if(half.length!==12||half.some(z=>z[2][1]))throw Error("singleton-free half branch");
const mask=P=>E.reduce((a,[i,j],b)=>P(i,j)?a|1<<b:a,0);
const b=mask((i,j)=>i<3&&j>=3),c=mask((i,j)=>j<5&&!(i===3&&j===4));
const extras=[[b,Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>2*+(i<3&&j<3&&i!==j)))]];
for(let t=0;t<3;t++)extras.push([c,Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>{
 if(i===5&&j===5)return 2*(2*t-4);
 if(i===5||j===5)return 2*(1-((i===3||i===4||j===3||j===4)?t:0));
 return 2*t*+((i===3&&j===4)||(i===4&&j===3));
}))]);
let cases=0;
for(const [m,V] of [...data.filter(([m,V])=>V[0][0]===0),...extras]){
 const C=32767^m;for(let H=C;;H=(H-1)&C){
  if(screen({mask:m,V},H))throw Error("integral branch survived "+[m,H]);
  cases++;if(!H)break;
 }
}
if(cases!==1216)throw Error("case count");
console.log({labeledGraphs:result.graphs,connectedNonbipartiteShapes:table.length,halfSingletonFreeTests:64*half.length,integralTests:cases});

```
