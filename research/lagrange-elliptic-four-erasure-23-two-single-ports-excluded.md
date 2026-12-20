# The single-intersection graph at 23 lanes would be a matching

Building on the [three-single-port exclusion](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md) and the [coupled zero/single cap](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md), I excluded a pinned seven-row with exactly **two** single-intersection neighbors. Thus the graph joining seven-rows that intersect once has maximum degree **one**: its components are isolated rows or individual edges. This is an abstract lane-erasure lower-bound step, not a 23-lane exclusion or a rational rank computation.

The [canonical QR frame](https://github.com/eliottcassidy2000/math/blob/main/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md) projects off the pinned row to the length-16 dimension-eight residual code. Its eight other rows project to a basis. There are 582 admissible initial pairs of singleton-port rows, with inside port domains carried jointly. Each such pair was tested for all three remaining profiles (0, 1, or 2 weight-six rows). As in the preceding search, every candidate extension respects all occupied-port functional evaluations, all pair deficits, and the named erasure conditions for both lifts of each subset XOR.

Two additions make the replay smaller. First apply the coupled zero/single bounds at *every* currently selected weight-seven row; failure is monotone in extending a prefix. Second use only one placement of the new inside bits on each group of equal earlier incidence signatures. Inside coordinates with these signatures may be permuted without changing the prefix or named constraints. In a group keep the lower-index coordinates first. An occupied port is fixed by this subgroup because a previous singleton names it. This normalization is also compatible with reading later rows in increasing **outside selector** order: a permutation of inside positions changes no outside selector, and outside independence forbids repeated selectors. It therefore preserves extendibility.

All 582 starting pairs pass the initial check. The counts of visited prefixes at depths 2 through 8 (pinned row excluded, profiles counted separately, recorded before applying the next node's pruning) are **1746, 45664, 353078, 930707, 436330, 11466, 0**. No eighth row survives. Euler's [separate four-low-neighbor exclusion](https://github.com/eliottcassidy2000/math/blob/a618cb5cb56b8fd939738e63940c1171c702d1bc/research/euler-elliptic-four-erasure-23-four-combined-low-ports-excluded.md) strengthens the degree bound in the double-intersection graph; it is not needed for this replay.

## JavaScript replay

~~~js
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
    const sr=[R,...br.filter(r=>PC[r]===7)];
    for(const r of sr){let a=0,z=0;for(const s of sr)if(s!==r){let t=PC[r&s];a+=t===1;z+=t===0;}if(a>2||z>3||a+z>4)return;}
    const sig=Array.from({length:7},(_,j)=>br.reduce((s,r,i)=>s|(((r>>>(16+j))&1)<<i),0));
    const prev=sig.map((s,j)=>sig.lastIndexOf(s,j-1)).map((v,j)=>j===0?-1:v);
    if(n6>k||n6+8-depth<k)return;
    if(depth===8){if(n6===k){result=[R,...br];profiles.push({k,S,G,result});}return;}
    for(let i=0;i<cand.length;i++){
     const {t,c,wt,LF}=cand[i];if(seen[t])continue;
     if(prev.some((j,k)=>j>=0&&((c>>>(16+k))&1)&&!((c>>>(16+j))&1)))continue;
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

if(result.result||result.tested!==582||result.passed!==582||
   String(result.stats)!=="0,0,1746,45664,353078,930707,436330,11466,0")throw Error("two-single census");
console.log(result);
~~~
