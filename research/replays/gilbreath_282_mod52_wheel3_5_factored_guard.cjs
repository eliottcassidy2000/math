const P=436273291,lo=P-12000,hi=P+12000,z=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++){let prime=true;for(let k=2;k*k<=d;k++)if(d%k===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)z[k-lo]=1;}
const ps=[]; for(let i=lo;i<=hi;i++)if(!z[i-lo])ps.push(i);
const k=ps.indexOf(P);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const left=ps.slice(k-22,k),right=ps.slice(k,k+247),whole=left.concat(right);

const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;

function blocks(T,M,W,base){
 const n=T.length-1,r=[T[0]];
 for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M;
 const U=Array.from({length:n+1},()=>Array(K+1).fill(false)),V=U.map(a=>a.slice());
 const ok=(i,j)=>W.every(p=>(r[i]+M*j)%p);
 U[0][0]=V[n][K]=true;
 for(let i=1;i<=n;i++){let x=false;for(let j=0;j<=K;j++){x||=U[i-1][j];U[i][j]=x&&ok(i,j);}}
 for(let i=n-1;i>=0;i--){let x=false;for(let j=K;j>=0;j--){x||=V[i+1][j];V[i][j]=x&&ok(i,j);}}
 const J=U.map((A,i)=>A.flatMap((b,j)=>b&&V[i][j]?[j]:[])),out=[];
 for(let l=1;l<n;l++)if(J[l].length>1){
  let rr=l;while(J[rr+1].length>1)rr++;
  let Z=new Map([[J[l-1][0],1n]]);
  for(let i=l;i<=rr;i++)Z=new Map(J[i].map(z=>[z,[...Z].reduce((a,[t,n])=>a+(t<=z?n:0n),0n)]));
  const c=[...Z.values()].reduce((a,n)=>a+n,0n),C=[];
  if(c>100000n)throw Error('large raw block');
  function go(i,t,X){if(i>rr){C.push([X.slice(),1]);return;}for(const u of J[i])if(u>=t){X.push(r[i]+M*u);go(i+1,u,X);X.pop();}}
  go(l,J[l-1][0],[]);if(BigInt(C.length)!==c)throw Error('count');out.push({l:l+base,r:rr+base,C});l=rr;
 }
 return out;
}
function combine(Q,L,R,cb){
 const x=Q.slice(L,R+1),a=arguments[4];
 function rec(i,w){
  if(i===a.length){cb(x,w);return;}
  const p=a[i];for(const [z,n] of p.C){for(let j=0;j<z.length;j++) x[p.l+j-L]=z[j];rec(i+1,w*n);}
 }
 rec(0,1);
}
function all(W){
 let Q=whole.slice(),a=blocks(left,52,W,0).concat(blocks(right,52,W,left.length)), mul=1;
 let peak=0,states=0,nonref=new Map,rows=null,hot=new Map,fail=null;
 for(let d=0;d<=245;d++){
  if(d>=235){
   const ad=new Map;
   combine(Q,0,Q.length-1,(z,w)=>{
    if(d===235)ad.set(z.join(),w*mul);
    for(let i=0;i<z.length;i++)if(z[i]>4){
     const j=213+(d-235)+i;hot.set(j,Math.max(hot.get(j)||0,d-234));
     if(((d-235)>=G(j)&&(d-235)<=Math.max(G(j),G(j-1)))||d===245)fail=[d,j,z[i]];
    }
   },a);
   if(d===235)rows=ad;
  }
  if(d===245)break;
  let next=fold(Q),B=[];
  for(let k=0;k<a.length;){
   let j=k+1,l=Math.max(0,a[k].l-1),r=Math.min(next.length-1,a[k].r);
   while(j<a.length&&a[j].l-1<=r){r=Math.min(next.length-1,Math.max(r,a[j].r));j++;}
   let A=new Map,cnt=0;
   combine(Q,l,r+1,(z,w)=>{let p=fold(z),key=p.join();let v=A.get(key);if(v)v[1]+=w;else A.set(key,[p,w]);cnt++;},a.slice(k,j));
   peak=Math.max(peak,cnt);states+=cnt;
   if(A.size===1)mul*=A.values().next().value[1];
   else{
    const s=[...A.values()];
    while(s.every(([x])=>x[0]===next[l])){s.forEach(([x])=>x.shift());l++;}
    while(s.every(([x])=>x.at(-1)===next[r])){s.forEach(([x])=>x.pop());r--;}
    B.push({l,r,C:s});
   }
   k=j;
  }
  if(B.length!==a.length)nonref.set(d+1,B.length);
  Q=next;a=B;
 }
 return {W,rows:[...rows],total:[...rows.values()].reduce((a,b)=>a+b,0),peak,states,events:[...nonref],hot:[...hot],fail};
}
const A=all([3,5]),B=all([3,5,7,11]);
const sizes=A.rows.map(x=>x[1]).sort((a,b)=>a-b);
const near=(X)=>X.rows.map(x=>x[0]).sort().join("|");
if(A.total!==184320||String(sizes)!=="69120,115200"||near(A)!==near(B)||
 A.fail||B.fail||A.peak!==120||A.states!==6635)throw Error("certificate");
const last=new Map(A.hot),ks=[...last.keys()].sort((a,b)=>a-b),dp=[0];
for(let j=1;j<=ks.length;j++){let z=0,v=Infinity;for(let i=j-1;i>=0;i--){z=Math.max(z,last.get(ks[i]));v=Math.min(v,dp[i]+ks[j-1]-ks[i]+1+z);}dp.push(v);}
if(dp.at(-1)!==30||Math.max(...last.values())!==10)throw Error("cost");
console.log({lifts:A.total,sizes,peak:A.peak,localStates:A.states,optimalGuard:dp.at(-1)});
