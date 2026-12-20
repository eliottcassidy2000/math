# The 23-lane QR frame cannot have four low-overlap seven-rows

A *low neighbor* of a pinned weight-seven row is another weight-seven row meeting it in zero or one lane. In a four-erasure bank with 23 lanes, a pinned row can have **at most three low neighbors, at most two of which are zero neighbors**. Thus if there are (m=7,8,9) weight-seven names, the graph joining two names that share two lanes must have minimum degree at least **3, 4, 5**, respectively. This is a restriction on the incidence graph, not a 23-lane exclusion.

The [coupled port census](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md) leaves only ((s,z)=(1,3),(2,2)) with four low neighbors, where (s) counts single ports and (z) counts zeros. To exclude all degree-three zero cases also test ((0,3)). We extend each seed exactly as in the [three-single-port exclusion](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md), but with the occupied parity domains shrunk by the zero-port selectors before the lift starts. Including those domains, rather than replacing a set of rows by its cardinality, is the same named-information distinction as in the [affine sixteen-bank atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d7c12c6137843c66d64b60aae3592de0fffb8e1d/abstract-concepts/elliptic-two-erasure-affine-sixteen-bank-census.md).

For each seed profile the remaining seven-rows must use exactly two ports, by the caps already proved. A remaining six-row must use zero or one port. The QR outside selectors must remain independent modulo the pinned row, and the same occupied-port linear functional must satisfy all named evaluations. The search retains both lifts of every subset XOR and applies the distance-five named outside test against every placed row. It enforces ambient distance six as well: an outside weight-five word cannot have the all-zero or all-one inside mask. Finally, if (m) rows have weight seven, total column incidence is (54+m). Convexity gives at least (39+2m) shared pair incidences; the individual pair ceilings give at most (36+\binom m2). The difference is the maximum total overlap deficit. All these filters are necessary, so not assigning unoccupied port functionals ahead of time cannot hide a possible completion.

| (single, zero) | Seeds | Pass initial tests | At depth 7 | At depth 8 |
|---|---:|---:|---:|---:|
| (0,3) | 120 | 120 | 0 | 0 |
| (1,3) | 88 | 32 | 0 | 0 |
| (2,2) | 1160 | 1152 | 9600 | 0 |

Depth excludes the pinned row. Counts sum over possible total numbers of weight-six rows, so a prefix can be counted under multiple totals. The table is an exhaustive finite check in the cited QR frame, not a claim about BSD or a finite procedure for elliptic-curve rank.

```js
function replay(fixedK,fixedZ){
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const PC=new Uint8Array(1<<23);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const R=127<<16;
let result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
function extend(S,G,Z){
  tested++;
  let B=S.map(t=>(D[t]|1<<(16+G.findIndex(g=>g.rows.includes(t)))));
  B.push(...Z.map(t=>D[t])); S=S.concat(Z);
  let W=[0],K=[0],seen=new Uint8Array(256);seen[0]=1;
  for(let i=0;i<S.length;i++){W.push(...W.map(w=>w^B[i]));K.push(...K.map(w=>w^S[i]));}
  for(let k of K)seen[k]=1;
  for(let w of W.slice(1)){
   if(!((w>>>16)&127)||((w>>>16)&127)===127){if(PC[w&65535]===5)return;}
   for(let r of B)if(w!==r&&Math.min(PC[w&~r],PC[(w^R)&~r])<5)return;
  }
  passed++;
  const P0=[];
  for(let t=1;t<256;t++)if(!seen[t]){
   let wo=PC[D[t]];
   if(wo<5||wo>7)continue;
   for(let inb=0;inb<128;inb++){
    let wi=PC[inb],wt=wo+wi,c=D[t]|(inb<<16);
    if(wt<6||wt>7||(wt===7&&wi<2)||B.some(r=>PC[r&c]>wt-5))continue;
    let LF=G.map((g,j)=>g.f.filter(l=>bit(l,t)===((wi-(inb>>j&1))&1)));
    if(LF.some(g=>!g.length))continue;
    P0.push({t,c,wt,LF});
   }
  }
  // Complete only the still possible total number k of weight-six rows.
  for(let k=0;k<=2;k++){
   const m=9-k, budget=36+m*(m-1)/2-39-2*m;
   let used=0, rows=[R,...B];
   for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++)used+=2-PC[rows[i]&rows[j]];
   if(used>budget)continue;
   function go(br,wlist,klist, cand,F,n6,sl){
    const depth=br.length;stats[depth]++;
    if(n6>k||n6+8-depth<k)return;
    if(depth===8){if(n6===k){result=[R,...br];profiles.push({k,S,G,result});}return;}
    for(let i=0;i<cand.length;i++){
     const {t,c,wt,LF}=cand[i];if(seen[t])continue;
     const n=n6+(wt===6?1:0);if(n>k)continue;
     let b=sl-(wt-5-PC[R&c]);for(let r of br)b-=Math.min(wt,PC[r])-5-PC[r&c];if(b<0)continue;
     let NF=F.map((l,j)=>l.filter(x=>LF[j].includes(x)));if(NF.some(l=>!l.length))continue;
     let ok=true,BW=[],BK=[];
     for(let j=0;j<wlist.length;j++){const w=wlist[j];
      if(w&&Math.min(PC[w&~c],PC[(w^R)&~c])<5){ok=false;break;}
      let v=w^c;
      if(PC[v&65535]===5&&(!(v>>>16)||!((v^R)>>>16))){ok=false;break;}
      if(br.some(r=>Math.min(PC[v&~r],PC[(v^R)&~r])<5)){ok=false;break;}
      BW.push(v);BK.push(klist[j]^t);
     }
     if(!ok)continue;
     for(let x of BK)seen[x]=1;
     go([...br,c],[...wlist,...BW],[...klist,...BK],cand.slice(i+1).filter(x=>!seen[x.t]&&PC[x.c&c]<=Math.min(x.wt,wt)-5),NF,n,b);
     for(let x of BK)seen[x]=0;
    }
   }
   go(B,W,K,P0,G.map(g=>g.f),0,budget-used);
  }
}

function dfs(S,W,G,A){
 const n=S.length;st[n]++;if(n===fixedK){
 function zero(H,start,F,Z){
   if(Z.length===fixedZ){extend(S,F,Z);return;}
   for(let a=start;a<256;a++)if(pc[D[a]]===7&&!H.includes(a)&&S.concat(Z).every(t=>pc[D[a]&D[t]]<=2)){
    const N=F.map(g=>({...g,f:g.f.filter(l=>!bit(l,a))}));if(!N.some(g=>!g.f.length))zero(H.concat(H.map(t=>t^a)),a+1,N,Z.concat(a));
   }
 }
 zero(W,1,G,[]);return;
 } if(n>max){max=n;witness={S,G};}
 if(n===8)return;
 for(let j=0;j<A.length;j++){
  const t=A[j];if(has[t])continue;
  const B=W.map(x=>x^t),N=A.slice(j+1).filter(u=>pc[D[u]&D[t]]<=2);
  for(let i=0;i<=Math.min(G.length,6);i++){
   let same=i<G.length;
   if(same&&(G[i].rows.length>=2||G[i].rows.some(u=>pc[D[u]&D[t]]>1)))continue;
   let NG=G.map((g,k)=>({rows:k===i?[...g.rows,t]:g.rows,f:g.f.filter(l=>bit(l,t)===+(k!==i))}));
   if(!same)NG.push({rows:[t],f:L.get(t).filter(l=>S.every(u=>bit(l,u)))});
   else NG[i].f=NG[i].f.filter(l=>L.get(t).includes(l));
   if(NG.some(g=>!g.f.length))continue;
   for(let x of B)has[x]=1;
   dfs([...S,t],[...W,...B],NG,N);
   for(let x of B)has[x]=0;
  }
 }
}
dfs([],[0],[],C);return {st,max,witness,result,profiles,tested,passed,stats};
}


for(const [s,z,expected] of [
  [0,3,[120,120,0,0]],
  [1,3,[88,32,0,0]],
  [2,2,[1160,1152,9600,0]],
]){
 const r=replay(s,z);
 const observed=[r.tested,r.passed,r.stats[7],r.stats[8]];
 if(r.result||String(observed)!==String(expected))throw Error(String(observed));
 console.log(s,z,observed);
}
```
