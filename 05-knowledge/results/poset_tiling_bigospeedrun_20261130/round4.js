// node round4.js
'use strict';
const assert=require('node:assert/strict');
const tri=(T,n)=>{
 let b=0;
 for(let a=0;a<n;a++)for(let c=a+1;c<n;c++)for(let d=c+1;d<n;d++)
 if(T[a][c]===T[c][d]&&T[a][d]!==T[a][c])b++;
 return b;
};
const ham=(T,n)=>{
 const dp=Array.from({length:1<<n},()=>new Int32Array(n));
 for(let a=0;a<n;a++)dp[1<<a][a]=1;
 for(let m=1;m<1<<n;m++)for(let a=0;a<n;a++)if(dp[m][a])
  for(let b=0;b<n;b++)if(!(m>>b&1)&&T[a][b])dp[m|1<<b][b]+=dp[m][a];
 return dp[(1<<n)-1].reduce((a,b)=>a+b);
};
const f=(k,l,x,y)=>{
 const q=k+l+1;
 return x*(k+1-x)+(y-k)*(q-y)+ +((x===k+1)!==(y>=k+1));
};
let totalExtensions=0, main;
for(let k=2;k<=6;k++)for(let l=2;l<=6;l++){
 const q=k+l+1,n=q+3,z=n-1, F=[[0,1],[k+1,1],[0,k+3]];
 for(let b=2;b<=q;b++)F.push([b,b+1]);
 assert(F.length===n-1);
 const P=Array.from({length:n},()=>Array(n).fill(false));
 for(const [a,b] of F)P[a][b]=true;
 for(let h=0;h<n;h++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)P[a][b] ||= P[a][h]&&P[h][b];
 const vals=new Map(), Hs=new Map();
 const add=L=>{
  const r=Array(n);L.forEach((v,i)=>r[v]=i);
  const x=L.slice(0,r[0]).filter(v=>v>=2&&v!==z).length,
  y=L.slice(0,r[1]).filter(v=>v>=2&&v!==z).length;
  let plus=0;
  for(let a=0;a<r[z];a++)for(let b=r[z]+1;b<n;b++)plus+=+P[L[a]][L[b]];
  let T=P.map((row,a)=>row.map((v,b)=>v||(!P[b][a]&&r[a]>r[b])));
  const d=tri(T,n);assert(d===f(k,l,x,y)+plus);
  assert(plus===0||plus>=Math.min(k,l)+1);
  vals.set(L.join(','),d);if(n===8)Hs.set(L.join(','),ham(T,n));
 };
 const extend=(L,rem)=>{
  if(!rem.length){add(L);return;}
  for(const a of rem)if(!rem.some(b=>P[b][a]))extend([...L,a],rem.filter(v=>v!==a));
 };
 extend([],Array.from({length:n},(_,i)=>i));
 totalExtensions+=vals.size;
 const blue=[...vals].filter(([,v])=>v===0).map(([L])=>L),
 target=[...vals].filter(([,v])=>v===1).map(([L])=>L);
 assert(blue.length===4&&target.length===2);
 const adj=L=>{
  const a=L.split(',').map(Number), out=[];
  for(let i=1;i<n;i++)if(!P[a[i-1]][a[i]]&&!P[a[i]][a[i-1]]){
   [a[i-1],a[i]]=[a[i],a[i-1]];out.push(a.join(','));[a[i-1],a[i]]=[a[i],a[i-1]];
  }
  return out;
 };
 const flood=(max, fn=vals)=>{
  const seen=new Set(blue),Q=[...blue];
  for(let i=0;i<Q.length;i++)for(const L of adj(Q[i]))if(!seen.has(L)&&fn.get(L)<=max){
   seen.add(L);Q.push(L);
  }
  return Q.some(L=>target.includes(L));
 };
 const m=Math.min(k,l),best=Math.min(...blue.flatMap(adj).map(x=>vals.get(x)).filter(d=>d>0)),
 peak=Math.floor((m+1)**2/4)+1;
 assert(best===m&&flood(peak)&&!flood(peak-1));
 if(n===8){
  let h=3;while(!flood(h,Hs))h++;
  assert(target.every(L=>Hs.get(L)===3)&&blue.every(L=>Hs.get(L)===1));
  main=[F,vals.size,blue,target,best,peak,h];
 }
}
console.log('25 frames checked against direct cyclic triangles and full adjacent-swap BFS:',totalExtensions,'extensions');
console.log('n=8 locks, extensions, blue, black, best neighbor, triangle peak, Hamilton peak:',JSON.stringify(main));
for(let k=2;k<=18;k++)for(let l=2;l<=18;l++){
 const q=k+l+1, peak=Math.floor((Math.min(k,l)+1)**2/4)+1;
 const reach=M=>{
  const Q=[[0,k],[k+1,q]],seen=new Set(Q.map(String));
  for(let i=0;i<Q.length;i++){
   const [a,b]=Q[i]; if(a===0&&b===q)return true;
   for(const [x,y] of [[a-1,b],[a+1,b],[a,b-1],[a,b+1]])
    if(x>=0&&x<=k+1&&y>=k&&y<=q&&x<=y&&f(k,l,x,y)<=M&&!seen.has(String([x,y]))){
      Q.push([x,y]);seen.add(String([x,y]));
    }
  }
  return false;
 };
 assert(reach(peak)&&!reach(peak-1));
}
console.log('289 projected grid peak checks passed, from (k,l)=(2,2) through (18,18)');
