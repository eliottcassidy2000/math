# Exactly 24 lanes for four erasures in the nine-CM trace bank

**The unrestricted optimum is 24.** This is the binary trace-lane design in the rank-nine multiquadratic quotient with the nine rational CM characters named, not a claim about elliptic-curve rank. [Kaczynski's explicit 24-lane bank](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md) gives the upper bound. This note finishes the computer-assisted 23-lane exclusion.

## Exhaustive split

* If any pair of weight-seven rows meet once, pin an endpoint. [The matching theorem and its exact replay](https://github.com/eliottcassidy2000/math/blob/9685517bf6262c27eefd404675fd40659d3c9ce4/research/gauss-elliptic-four-erasure-23-intersection-one-matching.md) imply exactly one such neighbor. Its weight-six outside projection has six canonical QR orbits, and its sole inside site can be fixed. All six fail to extend.
* Otherwise pin any weight-seven row. [Erdős's disjointness cap](https://github.com/eliottcassidy2000/math/blob/dff37f3b26c0b05151267834435a6db81dcbbda0/research/erdos-elliptic-four-erasure-23-at-most-three-low-overlap-neighbors.md) forces a weight-seven neighbor meeting it twice, since there are at least seven weight-seven rows. This gives a weight-five projection in the three canonical QR orbits, with its two inside sites fixed. All three fail to extend.

Both rows together use the [canonical QR frame and pair-deficit budgets](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md), with at most two weight-six rows. Keep both lifts of every subset XOR. In the first branch use [Euler's cap of three low-overlap neighbors](https://github.com/eliottcassidy2000/math/blob/a618cb5cb56b8fd939738e63940c1171c702d1bc/research/euler-elliptic-four-erasure-23-four-combined-low-ports-excluded.md) and the parity-function domain for the marked port. In the second branch singles are forbidden globally, and every seven-row has at most two disjoint seven-row neighbors. In both branches use [Weil's column-load bounds 5, 6, 7](https://github.com/eliottcassidy2000/math/blob/e01a96c109965a993391450f1f2ad4742060cec1/research/weil-elliptic-four-erasure-23-port-load-obstruction.md). Outside code transformations fixing the pinned row and inside permutations fixing the prefix preserve all the tests. The later extension order is increasing outside selector, independently of the chosen pivot. The inside mask is normalized by taking the earliest sites within each earlier membership class, so this does not constrain any outside ordering.

Counting DFS entries, including failed pruning calls and separate target weight profiles, depths 1 through 8 are: one single 18, 986, 10,382, 62,696, 173,706, 128,778, 4,273, 0; no singles 9, 699, 11,488, 79,640, 202,004, 82,476, 498, 0. Depth omits the primary pinned row R. Since 23 is impossible and 24 is explicit, the optimal density among these named banks is 24/512 = 3/64.

```js
function replay(zero){
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const PC=new Uint8Array(1<<23);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const R=127<<16;
let fixedK=1,result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
const inv=new Map(D.map((d,i)=>[d,i]));
const autos=[];
for(let a=1;a<17;a++){const P=Array.from({length:16},(_,j)=>(16+a*(j+1))%17);
 const M=D.map(x=>inv.get(P.reduce((y,b,j)=>y|(((x>>j)&1)<<b),0)));if(M.every(x=>x!==undefined))autos.push(M);}
function extend(S,G){
 if(autos.some(M=>M[S[0]]<S[0]))return;
  tested++;
  let B=zero ? S.map(t=>D[t]|(3<<16)) : S.map(t=>(D[t]|1<<(16+G.findIndex(g=>g.rows.includes(t)))));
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
    if(wt<6||wt>7||(wo===6&&wi===1)||B.some(r=>PC[r&c]>wt-5))continue;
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
    for (const r of br) if(PC[r]===7){
       let ones=+(PC[R&r]===1), zeros=+(PC[R&r]===0);
       for(const q of br)if(q!==r&&PC[q]===7){const c=PC[q&r];ones+=+(c===1);zeros+=+(c===0);}
       if(zero ? (ones>0||zeros>2) : (ones>1||zeros>3||ones+zeros>3))return;
    }
    const sig=Array.from({length:7},(_,j)=>br.reduce((m,r,i)=>m|(((r>>>(16+j))&1)<<i),0));
    const before=sig.map((s,j)=>sig.slice(0,j).reduce((m,t,i)=>m|(t===s?1<<i:0),0));
    if(n6>k||n6+8-depth<k)return;
    if(depth===8){if(n6===k){result=[R,...br];profiles.push({k,S,G,result});}return;}
    for(let i=0;i<cand.length;i++){
     const {t,c,wt,LF}=cand[i];if(seen[t])continue;
     const bmask=c>>>16;
     if(before.some((m,j)=>((bmask>>>j)&1)&&(m&~bmask)))continue;
     const n=n6+(wt===6?1:0);if(n>k)continue; if(wt===7&&PC[R&c]===0&&br.filter(r=>PC[r]===7&&!(R&r)).length>=2)continue;
     let b=sl-(wt-5-PC[R&c]);for(let r of br)b-=Math.min(wt,PC[r])-5-PC[r&c];if(b<0)continue;
     let NF=F.map((l,j)=>l.filter(x=>LF[j].includes(x)));if(NF.some(l=>!l.length))continue;
     
     let loadok=true;
     for(let bits=c;bits;bits&=bits-1){const bit=bits&-bits;if(br.reduce((n,x)=>n+ +(!!(bit&x)),+(!!(bit&R)))>=m-2){loadok=false;break;}}
     if(!loadok)continue;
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
 const n=S.length;st[n]++;if(n===fixedK){extend(S,G);return;}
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
if(zero){for(let t=1;t<256;t++)if(pc[D[t]]===5)extend([t],[]);}else dfs([],[0],[],C);return {st,max,witness,result,profiles,tested,passed,stats};
}

const a=replay(false), b=replay(true);
if(a.result||b.result||a.passed!==6||b.passed!==3||
 String(a.stats)!=="0,18,986,10382,62696,173706,128778,4273,0"||
 String(b.stats)!=="0,9,699,11488,79640,202004,82476,498,0")throw Error("23-lane exclusion");
console.log(a.stats,b.stats);
```
