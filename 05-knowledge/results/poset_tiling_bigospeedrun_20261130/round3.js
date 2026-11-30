// node round3.js
'use strict';
const assert=require('node:assert/strict');
function permutations(a){
 return a.length ? a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
}
const range=n=>Array.from({length:n},(_,i)=>i);
function lists(n){
 const V=range(n),P=permutations(V),E=V.flatMap((a)=>V.filter(b=>b>a).map(b=>[a,b])), C=(1<<E.length)-1;
 const I=V.map(a=>V.map(b=>a===b?-1:E.findIndex(([u,v])=>Math.min(a,b)===u&&Math.max(a,b)===v)));
 const perm=(s,gs)=>gs.reduce((t,[j,f],i)=>t|((((s>>i)&1)^f)<<j),0);
 const acts=P.map(p=>E.map(([a,b])=>[I[p[a]][p[b]],+(p[a]>p[b])]));
 const can=new Int32Array(C+1).fill(-1);
 for(let s=0;s<=C;s++) if(can[s]<0) for(const a of acts)can[perm(s,a)]=s;
 const H=s=>{
  const dp=Array.from({length:1<<n},()=>Array(n).fill(0));V.forEach(a=>dp[1<<a][a]=1);
  const arc=(a,b)=>a!==b&&((s>>I[a][b])&1)===+(a>b);
  for(let m=1;m<1<<n;m++)for(const a of V)if(dp[m][a])
   for(const b of V)if(!(m>>b&1)&&arc(a,b)) dp[m|1<<b][b]+=dp[m][a];
  return dp[(1<<n)-1].reduce((a,b)=>a+b);
 };
 const J=s=>Math.min(can[s],can[C^s]);
 return {V,P,E,I,C,can,J,H,perm,acts};
}
console.log('n raw ordinary converse');
for(let n=3;n<=7;n++){
 const {V,E,I,C,can,J,H,perm,acts}=lists(n);
 const ordinary=new Set(can), convo=new Set([...ordinary].map(J));
 console.log(n,C+1,ordinary.size,convo.size);
 const path=V.slice(1).map((_,i)=>[i,i+1]), star=V.slice(1).map(b=>[0,b]);
 const alt=path.map(([a,b])=>a%2?[b,a]:[a,b]);
 const double=[[0,1],...V.slice(2).map((v,i)=>i%2?[1,v]:[0,v])];
 const census=(name,F)=>{
   const M=V.map(()=>V.map(()=>false));F.forEach(([a,b])=>M[a][b]=true);
   for(const k of V)for(const a of V)for(const b of V)M[a][b] ||= M[a][k]&&M[k][b];
   let mask=0,bits=0; E.forEach(([a,b],i)=>{if(M[a][b]||M[b][a]){mask|=1<<i;bits|=+M[b][a]<<i;}});
   const free=C^mask, G=acts.filter(a=>(perm(bits,a)&mask)===bits && a.every(([j],i)=>(mask>>j&1)===(mask>>i&1)));
   const adjIso=new Set(),adjRev=new Set(),flatI=new Map(),flatR=new Map(),byMarked=new Set();
   let mi=0,mc=0,mark=0,extraI=0,extraR=0,extraR2=0;let counter=null;
   for(let t=free;;t=(t-1)&free){
    const x=bits|t,y=x^free;let p=x;
    for(const a of G)p=Math.min(p,perm(x,a));
    if(!byMarked.has(p)){
     byMarked.add(p);let fix=G.some(a=>perm(x,a)===y);
     mark+=+fix; mi+=+(can[x]===can[y]);mc+=+(J(x)===J(y));
     extraI+=+(!fix&&can[x]===can[y]);extraR+=+(!fix&&J(x)===J(y));
     extraR2+=+(can[x]!==can[y]&&J(x)===J(y));
     adjIso.add(can[x]);adjRev.add(J(x));
     const i=can[x],j=J(x);
     if(flatI.has(i)&&flatI.get(i)!==can[y]&&H(flatI.get(i))!==H(y)&&!counter)
       counter=[x,can[x],y,can[y],H(x),H(y),flatI.get(i),H(flatI.get(i))];
     flatI.set(i,can[y]);
     if(!flatR.has(j))flatR.set(j,new Set());flatR.get(j).add(J(y));
    }
    if(t===0)break;
   }
   console.log(name,'group',G.length,'marked',byMarked.size,'ordinary',adjIso.size,'converse',adjRev.size,
    'fixed',mark,mi,mc,'new-fixed',extraI,extraR,extraR2,'multivalent',[...flatR.values()].filter(a=>a.size>1).length);
   return {counter,J,H,can,free,bits,G};
 };
 census('source-star',star); const altData=census('alternating-path',alt); const doubleData=census('source-double-star',double);
 const m=altData.counter??doubleData.counter;
 if(m){
  const Z=altData.counter?altData:doubleData;
  const [x,i,y,j,h,k,i2,k2]=m; let w;
  for(let t=Z.free;;t=(t-1)&Z.free){
   const v=Z.bits|t;
   if(can[v]===i&&can[v^Z.free]===i2){w=v;break;}
   if(t===0)break;
  }
  assert(w!==undefined&&H(x)===H(w)&&H(x^Z.free)!==H(w^Z.free)&&J(x^Z.free)!==J(w^Z.free));
  console.log('same chart counterexample',n,altData.counter?'alternating-path':'source-double-star', 'locked mask',C^Z.free,'locked bits',Z.bits,'masks',x,w,'partners',x^Z.free,w^Z.free,'path counts',h,k,k2);
 }
}

const {can,J,H}=lists(5);
assert(can[884]===can[886]&&H(884)===5);
assert((884^(1023^657))===538&&(886^(1023^657))===536);
assert(H(538)===3&&H(536)===5&&J(538)!==J(536));
console.log('nontransitive five-vertex control: 884/886 -> 538/536; path counts 5 -> 3/5');
