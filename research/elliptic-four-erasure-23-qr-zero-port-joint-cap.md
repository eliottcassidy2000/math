# Joint zero-port and single-port cap in the four-erasure QR frame

[Euler now excludes three single-port seven-rows](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md), so at most two of the other seven-rows can meet a pinned seven-row in one site. The **degree-zero and degree-one neighbors must be constrained jointly**: at most three seven-rows avoid the pinned row; if two seven-rows meet it in one site, at most two can avoid it. Consequently in a hypothetical 23-lane bank with m=7,8,9 weight-seven rows, at least **2,3,4** of the other seven-rows respectively *meet the pinned row twice*. This does not exclude 23 yet.

## Coupled constraint

Use the [same QR frame and named parity domains](https://github.com/eliottcassidy2000/math/blob/04f54bfe3e46b89c88fc8121f9bbb0526ea6d0cf/research/elliptic-four-erasure-23-single-port-cap-five.md). A seven-row with zero ports is an outside weight-seven QR word and has no inside bits. Its outside selector therefore has value zero under the parity functional of each occupied port. Thus it is not enough to choose independent zero-port and single-port packs separately. Every prospective zero-port row restricts all existing functional domains by that zero evaluation. Outside words remain independent as a joint set, and all pair intersections are at most two, or at most one for two singles sharing their inside coordinate.

The exact census below first makes independent single-port packs with their joint functional domains, then extends them by zero-port rows. If triples or larger single-port packs are retained for reproducibility despite Euler's exclusion, the histogram starts as follows. Entries are numbers of prefixes in this relaxation, not actual banks.

    single ports \ zero ports     0       1      2     3
    0                              1      40    236   120
    1                             44     744   1372    88
    2                            582    3152   1160     0

No four zero-port rows are compatible even before the port domains. Thus in the profiles still open, at most four of the other seven-rows may occupy zero or one site in total. The other seven-rows must each use two sites, implying the stated 2,3,4 lower bounds. Equivalently, among the seven-row names the graph joining pairs with intersection two has minimum degree at least m−5. The zero/one graph cannot be analyzed by taking its two color layers independently.

```js
const r=(()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const Z=Array.from({length:256},(_,i)=>i).filter(i=>pc[D[i]]===7), joint={};let examples={};
function zero(S,W,G){
 const A=Z.filter(t=>!has[t]&&S.every(u=>pc[D[u]&D[t]]<=2));
 function go(W,F,A,T){
  const key=S.length+","+T.length;joint[key]=(joint[key]||0)+1;examples[key]={S,T};
  for(let i=0;i<A.length;i++){
   const r=A[i];if(has[r])continue;
   const N=F.map(ff=>ff.filter(l=>!bit(l,r)));if(N.some(ff=>!ff.length))continue;
   const B=W.map(w=>w^r);for(let w of B)has[w]=1;
   go(W.concat(B),N,A.slice(i+1).filter(t=>pc[D[t]&D[r]]<=2),[...T,r]);
   for(let w of B)has[w]=0;
  }
 }
 go(W,G.map(g=>g.f),A,[]);
}

function dfs(S,W,G,A){
 const n=S.length;st[n]++;zero(S,W,G);
 if(n>max){max=n;witness={S,G};}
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
dfs([],[0],[],C);return {st,max,witness,joint,examples};
})();
if(r.joint["0,3"]!==120||r.joint["1,3"]!==88||r.joint["2,2"]!==1160||r.joint["2,3"]||
   Object.keys(r.joint).some(k=>+k.split(",")[1]>=4))throw Error("coupled census");
console.log(r.joint);
```

The [named cut compatibility in the tournament matrix](https://github.com/eliottcassidy2000/math/blob/dbaf5c5fe0c83d20113e008b4db802f8f817ac22/research/elliptic-four-erasure-23-qr-port-parity-collisions.md) above is tracked through a *single* tuple of domains here. As with the [Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md), keeping only the dimension of observed support misses the named parity test; and the [mixed-profile exclusion at three erasures](https://github.com/eliottcassidy2000/math/blob/d3ae3b0ca082559ecc4a7e71c38cd7d520229773/research/elliptic-nineteen-lane-mixed-weight-five-cap.md) shows how a coupled bound can force a different weight class before completing a lift.
