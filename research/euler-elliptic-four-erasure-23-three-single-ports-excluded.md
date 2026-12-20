# Three single-port seven-rows also fail at 23 lanes

Starting at three single-port rows instead of four in the [QR residual join](https://github.com/eliottcassidy2000/math/blob/690d41ec9758efbc5d5102cb8ab7fccae7815335/research/elliptic-four-erasure-23-four-single-ports-excluded.md) closes the entire three-single branch. The prior result rules out any additional single-port row, so the extension step needs only zero- and two-port seven-rows and the two kinds of six-rows.

All 2,152 independent three-single prefixes pass the initial named tests. Across total six-row counts 0,1,2 the extension counts at depths 3 through 8 are 5800, 318700, 2812336, 1959856, 40320, 0. Depth excludes the pinned row. Thus the graph on weight-seven names in a hypothetical 23-lane bank has maximum degree **two** when edges denote intersection exactly one. This is not an exclusion of the degree-two, degree-one or degree-zero cases.

The replay preserves both lifts of every subset XOR, intersects the functional domains of the named inside sites, and applies the total pair-deficit bound for each profile. These are necessary conditions, so no unexamined extensions can be lost under their pruning.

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
let fixedK=3,result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
function extend(S,G){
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

if(result.result||result.tested!==2152||result.passed!==2152||
   String(result.stats)!=="0,0,0,5800,318700,2812336,1959856,40320,0")throw Error("three-single census");
console.log(result);
```
