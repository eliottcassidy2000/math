const P=436273291,lo=P-12000,hi=P+12000,z=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++){let prime=true;for(let k=2;k*k<=d;k++)if(d%k===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)z[k-lo]=1;}
const ps=[]; for(let i=lo;i<=hi;i++)if(!z[i-lo])ps.push(i);
const k=ps.indexOf(P);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function lifts(T,M,W,cap=3000){
 const n=T.length-1,r=[T[0]];for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M, C=Array.from({length:n+1},()=>new Int32Array(K+1));C[n][K]=1;
 for(let i=n-1;i>=0;i--){let s=0;for(let j=K;j>=0;j--){s=Math.min(cap+1,s+C[i+1][j]);if(W.every(p=>(r[i]+M*j)%p!==0))C[i][j]=s;}}
 const B=[];if(C[0][0]<=cap)go(1,0,[T[0]]);function go(i,v,A){if(i>n){B.push(A.slice());return;}for(let j=v;j<=K;j++)if(C[i][j]){A.push(r[i]+M*j);go(i+1,j,A);A.pop();}}
 return {n:C[0][0],K,B};
}
const left=ps.slice(k-22,k),right=ps.slice(k,k+247),whole=left.concat(right),ref=[whole];for(let d=1;d<=235;d++)ref.push(fold(ref.at(-1)));
const same=(a,b)=>a.every((v,i)=>v===b[i]);


const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;
const run=Q=>{
 let a=Int32Array.from(Q),b=new Int32Array(a.length),n=a.length, report, hot=[];
 for(let d=0;d<=245;d++){
  if(d>=235){
   const v=d-235;
   if(v===0)report=a.subarray(0,n).join(",");
   for(let i=0;i<n;i++)if(a[i]>4){
    const j=213+v+i;hot.push([j,v]);
    if((v>=G(j)&&v<=Math.max(G(j),G(j-1)))||d===245)throw Error("hot tested cell");
   }
  }
  for(let i=0;i<n-1;i++)b[i]=Math.abs(a[i+1]-a[i]);n--;[a,b]=[b,a];
 }
 return {report,hot};
};
const data=[
 [64,[3],true,360,[132,228],[282]],
 [64,[3,5],false,3648,[48,3600],[26,90,154,218,282]],
 [52,[3,5,7,11],true,6912,[],[282]], [56,[3,5],true,3456,[],[282]]
];
for(const [m,w,f,n,h,g] of data){
 const L=f?lifts(left,m,w,10000).B:[[]],R=lifts(f?right:whole,m,w,10000).B;
 if(L.length*R.length!==n)throw Error("lift count");
 const rows=new Map(),gs=new Set(), last=new Map();
 for(const a of L)for(const b of R){
  const q=a.concat(b),r=run(q); gs.add(q[22]-q[21]);rows.set(r.report,(rows.get(r.report)||0)+1);
  for(const [j,d] of r.hot)last.set(j,Math.max(last.get(j)||0,d+1));
 }
 const sizes=[...rows.values()].sort((a,b)=>a-b),gaps=[...gs].sort((a,b)=>a-b);
 if(h.length&&h.join()!==sizes.join()||g.join()!==gaps.join())throw Error("rows or marked gap");
 const ks=[...last.keys()].sort((a,b)=>a-b),dp=[0];
 for(let j=1;j<=ks.length;j++){let z=0,v=Infinity;for(let i=j-1;i>=0;i--){z=Math.max(z,last.get(ks[i]));v=Math.min(v,dp[i]+ks[j-1]-ks[i]+1+z);}dp.push(v);}
 if(dp.at(-1)!==30)throw Error("cost");
 console.log({m,w,f,n,sizes,gaps,cost:dp.at(-1),lastDepth:234+Math.max(...last.values())});
}
