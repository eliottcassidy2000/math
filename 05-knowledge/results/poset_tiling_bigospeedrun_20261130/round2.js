// node round2.js
'use strict';
const assert = require('node:assert/strict');
function perms(a) {
  return a.length===0 ? [[]] : a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));
}
function frame(n,F) {
 const P=Array.from({length:n},()=>Array(n).fill(false)), all=perms([...Array(n).keys()]);
 F.forEach(([a,b])=>P[a][b]=true);
 for(let k=0;k<n;k++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)P[a][b] ||= P[a][k]&&P[k][b];
 assert(P.every((r,i)=>!r[i]));
 const E=P.flatMap((r,a)=>r.flatMap((_,b)=>a<b&&!P[a][b]&&!P[b][a]?[[a,b]]:[]));
 const G=all.filter(g=>P.every((r,a)=>r.every((x,b)=>x===P[g[a]][g[b]])));
 const ix=new Map(E.map(([a,b],i)=>[a*n+b,i])), k=(1<<E.length)-1;
 const acts=G.map(g=>E.map(([a,b])=>{
   const x=g[a],y=g[b]; return [ix.get(Math.min(x,y)*n+Math.max(x,y)),x>y?1:0];
 }));
 const apply=(a,s)=>a.reduce((t,[j,f],i)=>t|((((s>>i)&1)^f)<<j),0);
 let plain=0,twist=0;
 for(const a of acts){
   let fp=1,ft=1; const seen=[];
   for(let i=0;i<a.length;i++)if(!seen[i]){
     let j=i,L=0,f=0;do{seen[j]=true;f^=a[j][1];L++;j=a[j][0];}while(j!==i);
     fp*=f?0:2;ft*=(f===(L&1))?2:0;
   }
   plain+=fp;twist+=ft;
 }
 const seen=new Set();let q=0,loops=0,blue=0,blueLoops=0;
 const ok=(s,a,b)=>P[a][b] || (!P[b][a] && (((s>>ix.get(Math.min(a,b)*n+Math.max(a,b)))&1)===+(a>b)));
 const trans=(s)=>{for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
   if(ok(s,a,b)===ok(s,b,c)&&ok(s,b,c)!==ok(s,a,c))return false;
 }return true;};
 for(let s=0;s<=k;s++)if(!seen.has(s)){
   const O=new Set(acts.map(a=>apply(a,s))); for(const x of O)seen.add(x);
   q++;const loop=O.has(s^k);loops+=+loop;
   if(trans(s)&&trans(s^k)){blue++;blueLoops+=+loop;}
 }
 assert(q===plain/G.length&&loops===twist/G.length);
 return [n,E.length,G.length,q,loops,blue,blueLoops];
}
console.log('frame n free group boards folded-fixed blue-endpoint-orbits blue-fixed');
for(let n=3;n<=7;n++) {
 const path=Array.from({length:n-1},(_,i)=>[i,i+1]);
 const star=(r)=>Array.from({length:n-1},(_,i)=>i<r?[i+1,0]:[0,i+1]);
 const alt=path.map(([a,b])=>a%2?[b,a]:[a,b]);
 const double=[[0,1],...Array.from({length:n-2},(_,i)=>i%2?[1,i+2]:[0,i+2])];
 for(const [name,F] of [['path',path],['one-sided star',star(0)],['balanced star',star(Math.floor((n-1)/2))],['alternating path',alt],['source double star',double]]) console.log(name,...frame(n,F));
}
// Test the modular cell decoder and margins, with an even-size dummy.
for(let n=3;n<=128;n++){
 const N=n+(1-n%2), C=(N-1)/2, used=new Set();
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
   const r=((a+b)*(N+1)/2)%N, d=Math.min((b-a)%N,N-(b-a)%N);
   assert(d>=1&&d<=C);const A=(r-d*(N+1)/2+N*N)%N,B=(r+d*(N+1)/2)%N;
   assert(Math.min(A,B)===a&&Math.max(A,B)===b);
   assert(!used.has(r*N+d));used.add(r*N+d);
 }
 assert(used.size===n*(n-1)/2);
}
console.log('modular pair decoder verified at 126 sizes, through n=128');
