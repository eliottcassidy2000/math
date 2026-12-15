const assert=require('node:assert/strict');
function solve(n,rules,read){
 const W=Math.max(...rules);if(!W)return true;
 const N=W+1,id=Array.from({length:N},(_,i)=>1<<i);
 function mul(A,B){return A.map(bits=>{let z=0;for(let i=0;i<N;i++)if((bits>>>i)&1)z^=B[i];return z;});}
 const tr=A=>A.reduce((s,v,i)=>s^((v>>>i)&1),0);
 const T=(j,b)=>id.map((_,i)=>{const z=b?0:Math.min(i+1,W);return rules[j]&&z>=rules[j]?0:1<<z;});
 let G=Array.from({length:n},(_,i)=>({rep:i,M:[T(i,0),T(i,1)]}));
 const mix=({rep,M})=>rep<0?M[0]:M[0].map((v,i)=>v^M[1][i]);
 const all=()=>G.map(mix).reduce(mul,id);
 if(tr(all())){
   G=G.map(({rep,M})=>({rep:-1,M:[M[read(rep)]]}));return !!tr(all());
 }
 for(;;){
  const live=G.flatMap((g,i)=>g.rep>=0?[i]:[]);
  if(live.length<=1)return !!tr(G.map(g=>g.M[0]).reduce(mul,id));
  let pref=[id],suff=Array(G.length+1);suff[G.length]=id;
  for(let i=0;i<G.length;i++)pref.push(mul(pref[i],mix(G[i])));
  for(let i=G.length-1;i>=0;i--)suff[i]=mul(mix(G[i]),suff[i+1]);
  const z=live.find(i=>!tr(mul(mul(pref[i],G[i].M[1]),suff[i+1])));
  if(z!==undefined){const {rep,M}=G[z];G[z]={rep:-1,M:[M[read(rep)]]};}
  else{
   const [i,j]=live,a=G[i],b=G[j],x=read(a.rep,b.rep);
   const C=G.slice(i+1,j).reduce((M,g)=>mul(M,g.M[0]),id);
   G.splice(i,j-i+1,{rep:a.rep,M:[0,1].map(t=>mul(mul(a.M[t],C),b.M[t^x]))});
  }
  assert.equal(tr(all()),0);
 }
}
function check(rules,words){
 const n=rules.length;let worst=0;
 for(const x of words){
  let z=0;const read=(...is)=>{z++;return is.reduce((r,i)=>r^((x>>>i)&1),0);};
  const actual=rules.every((w,j)=>w===0||Array.from({length:w},(_,k)=>((x>>>((j-k+n)%n))&1)).some(Boolean));
  assert.equal(solve(n,rules,read),actual);worst=Math.max(worst,z);
 }
 return worst;
}
let total=0;
for(let n=2;n<=8;n++)for(let w=1;w<=n;w++){
 const words=Array.from({length:1<<n},(_,i)=>i);
 assert.equal(check(Array(n).fill(w),words),n-(w%2===0&&n%(w+1)===0?1:0));total+=words.length;
}
let seed=2371;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8);
for(const [n,w] of [[10,4],[15,4],[14,6],[21,6],[18,8]]){
 const words=Array.from({length:240},()=>rnd()&((1<<n)-1));
 const cost=check(Array(n).fill(w),words);assert(cost<=n-1);total+=words.length;
}
for(let n=3;n<=7;n++)for(let z=0;z<30;z++){
 const words=Array.from({length:1<<n},(_,i)=>i),r=Array.from({length:n},()=>rnd()%(n+1));total+=words.length;
 const count=words.filter(x=>r.every((w,j)=>w===0||Array.from({length:w},(_,k)=>((x>>>((j-k+n)%n))&1)).some(Boolean))).length;
 if(count>0&&count<words.length)assert.equal(check(r,words),n-(count%2===0?1:0));
}
console.log({checkedTranscripts:total});
