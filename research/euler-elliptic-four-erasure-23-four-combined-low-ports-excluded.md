# At most three other seven-rows meet a pinned seven-row fewer than twice

Combine the [joint zero/single cap of four](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md) with the [exclusion of three single-port rows](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md). The only remaining ways to have four low-contact neighbors are two single plus two zero, or one single plus three zero.

The joint relaxation gives respectively 1,160 and 88 prefixes. Feed each into the named-distance join, representing each outside selector by its matching full word, retaining both lifts and the occupied functional domains. Any remaining weight-seven row must use two inside bits: a fifth low-contact row is forbidden by the existing cap. Weight-six rows retain both their allowed types. Every prefix is tried against each feasible final number of six-rows with its pair-deficit budget.

1,184 of the 1,248 prefixes pass the initial direct checks. The join counts at depths 4 through 8 (excluding the pinned row) are 2368, 46000, 66800, 9600, 0, so none extends. In the possible profiles with 7, 8, or 9 weight-seven rows, the graph joining pairs that meet twice has minimum degree **3, 4, or 5**, respectively. This constrains the remaining search but does not rule out 23 lanes.

```js
const r=(()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;

const PC=new Uint8Array(1<<23);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const R=127<<16;
let fixedK=4,result=null, tested=0,passed=0, stats=Array(9).fill(0),profiles=[];
function extend(S,G,T,kind){
  tested++;
  let B=S.map(t=>(D[t]|1<<(16+G.findIndex(g=>g.rows.includes(t)))));
  B.push(...T.map(t=>D[t]));S=S.concat(T);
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
    if(wt<6||wt>7||(wo===6&&wi===1)||(wo===7&&wi===0)||B.some(r=>PC[r&c]>wt-5))continue;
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


const Z=Array.from({length:256},(_,i)=>i).filter(i=>pc[D[i]]===7), joint={};let examples={};
function zero(S,W,G){
 const A=Z.filter(t=>!has[t]&&S.every(u=>pc[D[u]&D[t]]<=2));
 function go(W,F,A,T){
  const key=S.length+","+T.length;joint[key]=(joint[key]||0)+1;examples[key]={S,T};
 if(S.length+T.length===4){extend(S,G.map((g,i)=>({...g,f:F[i]})),T,key);return;}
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
 if(n===2)return;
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
dfs([],[0],[],C);return {st,max,witness,joint,examples,result,profiles,tested,passed,stats};
})();

if(r.result||r.tested!==1248||r.passed!==1184||String(r.stats)!=="0,0,0,0,2368,46000,66800,9600,0")
 throw Error("joint low-port exclusion");
console.log(r);
```
