# Intersection-one seven-row pairs form a matching at 23 lanes

In the four-erasure bank for the nine rational CM names, suppose a 23-lane solution has a weight-seven row R meeting two other weight-seven rows in one site each. There cannot be a third, by [Euler's three-single exclusion](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md). The exact replay below rules out the two-single case too. Hence the intersection-one graph on the weight-seven names is a **matching**, possibly empty. This is not an exclusion of 23 lanes.

Use the same [shortened QR pivot](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md), and preserve both lifts of every subset XOR, with the same named outside tests and incidence budget as Euler's three-single replay. I also retain [Kaczynski's coupled zero/one cap](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md): for every currently named seven-row, at most two singles, three zeros, and four combined. At the pinned row, two singles allow at most two zeros. The replay uses the older cap four throughout, so the subsequent cap-three refinement is not needed.

The 582 labeled two-single prefixes reduce to 76 under multiplicative symmetries of the QR residual; same and distinct inside ports stay separate. At extension, permute only inside sites with identical membership in all preceding rows; the new support fills the earliest sites within each such class. This preserves existing occupied-port domains because those ports have distinct nonzero prefix signatures; the only possible redundant label permutations are among unused sites. Keep extension rows in increasing outside-selector order, which is unaffected by all these inside permutations. All sampled canonical completions are necessary-condition candidates, not automatically valid banks. There are 1,547 depth-seven prefixes counted across profiles and no depth-eight prefix, where depth counts rows besides R.

A structural corollary: on the seven-row subspace, the binary overlap Gram matrix is I plus the matching adjacency. Each matched pair contributes one radical generator, the sum of its two rows, of weight 12. This retains the names of the pairs, rather than just their number. It combines the incidence-staircase budget, the QR coordinate symmetry, and the named Gram perspective used for tournament comparisons.

```js
const result=(()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const PC=new Uint8Array(1<<23);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const R=127<<16;
let fixedK=2,result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
const inv=new Map(D.map((d,i)=>[d,i]));
const autos=[];
for(let a=1;a<17;a++){const P=Array.from({length:16},(_,j)=>(16+a*(j+1))%17);
 const M=D.map(x=>inv.get(P.reduce((y,b,j)=>y|(((x>>j)&1)<<b),0)));if(M.every(x=>x!==undefined))autos.push(M);}
function extend(S,G){
 if(autos.some(M=>{const a=Math.min(M[S[0]],M[S[1]]),b=Math.max(M[S[0]],M[S[1]]);
 return a<S[0]||(a===S[0]&&b<S[1]);}))return;
  tested++;
  let B=S.map(t=>(D[t]|1<<(16+G.findIndex(g=>g.rows.includes(t)))));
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
       if(ones>2||zeros>3||ones+zeros>4)return;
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
dfs([],[0],[],C);return {st,max,witness,result,profiles,tested,passed,stats};
})();

if(result.result||result.tested!==76||result.passed!==76||
   String(result.stats)!=="0,0,228,5958,46918,126267,59654,1547,0")throw Error("two-single census");
console.log(result);
```
