'use strict';

function census(c,r){
 const n=2*c*r+1, d=2*r, p=Array.from({length:n},(_,x)=> x===0?0:1+d*Math.floor((x-1)/d)+((x-1+d+1)%d));
 const idx=Array.from({length:n},()=>Array(n)), edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=edges.length;edges.push([i,j]);}
 const seenE=new Set(), blocks=[], inv=[];
 for(let k=0;k<edges.length;k++)if(!seenE.has(k)){
  let [i,j]=edges[k], z=k,s=0; const B=[];
  do{seenE.add(z);B.push([z,s^(i>j)]);i=p[i];j=p[j];z=idx[i][j];s^=1;}while(z!==k);
  if((s^(i>j))!==0)throw Error('inconsistent'); blocks.push(B);
 }
 for(const [b,B] of blocks.entries())for(const [k,s] of B)inv[k]=[b,s];
 const gens=[];
 if(r===1){
  const perm=Array.from({length:n},(_,i)=>i);
  function add(a){gens.push(blocks.map(B=>{const [i,j]=edges[B[0][0]];const [b,s]=inv[idx[a[i]][a[j]]];return [b,s^(a[i]>a[j])]}));}
  let a=perm.slice();[a[1],a[2]]=[a[2],a[1]];add(a);
  for(let j=1;j<c;j++){a=perm.slice();for(let k=0;k<2;k++)[a[2*j-1+k],a[2*j+1+k]]=[a[2*j+1+k],a[2*j-1+k]];add(a);}
 }
 const b=blocks.length, regular=new Set(), classes={};
 if(b>23)throw Error('too large');
 const deg=new Int16Array(n);
 for(let m=0;m<(1<<b);m++){
  deg.fill(0);
  for(let t=0;t<b;t++)for(const [k,s] of blocks[t])deg[edges[k][((m>>t)&1)^s]]++;
  if(deg.every(x=>x===(n-1)/2))regular.add(m);
 }
 const count=regular.size;
 for(const m of regular){
  const q=[m];regular.delete(m);
  for(let t=0;t<q.length;t++)for(const g of gens){
   let y=0;for(let j=0;j<b;j++)y|=((((q[t]>>g[j][0])&1)^g[j][1])<<j);
   if(regular.delete(y))q.push(y);
  }
  const out=new Int32Array(n);
  for(let k=0;k<edges.length;k++){const [i,j]=edges[k], [h,s]=inv[k];if(((m>>h)&1)^s)out[j]|=1<<i;else out[i]|=1<<j;}
  const dp=Array.from({length:1<<n},()=>new Int32Array(n));
  for(let i=0;i<n;i++)dp[1<<i][i]=1;
  for(let mask=1;mask<1<<n;mask++)for(let i=0;i<n;i++) if(dp[mask][i]) for(let t=out[i]&~mask;t;t&=t-1){const a=t&-t;dp[mask|a][31-Math.clz32(a)]+=dp[mask][i];}
  const h=dp[(1<<n)-1].reduce((a,b)=>a+b);
  if(r!==1){classes[h]=(classes[h]??0)+1;continue;}
  let fixed=0;
  function path(a,mask){if(a.length===c){
    const w=a.concat([0],a.slice().reverse().map(i=>p[i]));
    if(w.every((i,j)=>j===0||((out[w[j-1]]>>i)&1)))fixed++;return;
  }
  for(let i=1;i<n;i+=2)if(!(mask&(1<<i))){path(a.concat([i]),mask|(1<<i));path(a.concat([i+1]),mask|(1<<i));}}
  path([],0);
  let den=2**c;for(let i=2;i<=c;i++)den*=i;
  (classes[h]??=[]).push([q.length,den/q.length,fixed,fixed*q.length/den]);
 }
 return {n,r,c,b,count,classes};
}
for(const [c,r] of [[1,1],[2,1],[3,1],[4,1],[1,3]]) console.log(JSON.stringify(census(c,r)));
