"use strict";
const A=require("node:assert/strict");
const fa=n=>n?BigInt(n)*fa(n-1):1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
// Shared odd-part enumerator. Store the append energy rather than enumerate permutations.
function values(n){
 const f=fa(n);let bin=0n,even=0n,odd=0n;
 function rec(rem,k,L,z,e){
  if(!rem){
    const w=f/z;bin+=w<<BigInt(e);even+=w<<BigInt(2*e);odd+=w<<BigInt(2*e+L.length);return;
  }
  for(let j=k;j<=rem;j+=2){let m=1;for(let v of L)if(v===j)m++;
    rec(rem-j,j,L.concat(j),z*BigInt(j*m),e+(j-1)/2+L.reduce((s,x)=>s+gcd(x,j),0));}
 }
 rec(n,1,[],1n,0);
 for(const x of [bin,even,odd])A.equal(x%f,0n);
 return [bin/f,even/f,odd/f];
}
const vv=Array.from({length:31},(_,n)=>values(n));
A.deepEqual(vv.slice(0,12).map(v=>v[0]),[1n,1n,1n,2n,4n,12n,56n,456n,6880n,191536n,9733056n,903753248n]);
A.deepEqual(Array.from({length:13},(_,n)=>vv[n>>1][n%2?2:1]),[1n,1n,1n,2n,2n,8n,12n,88n,176n,2752n,8784n,279968n,1492288n]);
A.equal(vv[20][0],645022068557873570931850526424042500096n);
A.equal(vv[24][0],195692027657521876084316842660833482785173437775365039898624n);
A.equal(vv[25][0],131326696677895002131450257709457767457170027052967027982788816896n);
const U=vv.map(v=>v[0]), C=U.map((_,n)=>vv[n>>1][n%2?2:1]), S=[0n], K=[1n];
for(let n=1;n<U.length;n++){
 S[n]=U[n]-S.slice(1).reduce((s,v,i)=>s+v*U[n-1-i],0n);
 K[n]=C[n]-Array.from({length:n>>1},(_,i)=>U[i+1]*K[n-2*i-2]).reduce((a,b)=>a+b,0n);
 A.ok(K[n]>=0n && K[n]<=S[n]);
}
const arc=(r,i,j)=>r[i]>>j&1;
function census(n){
 const free=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)free.push([i,j]);
 const m=free.length, L=(1<<m)-1, ix=new Map(free.map(([i,j],k)=>[i*n+j,k]));
 function R(t){const r=Array.from({length:n},(_,i)=>i+1<n?1<<(i+1):0);free.forEach(([i,j],k)=>{if(t>>k&1)r[i]|=1<<j;else r[j]|=1<<i;});return r;}
 const id=new Int32Array(1<<m);id.fill(-1);const cls=[];
 for(let t=0;t<=L;t++)if(id[t]<0){
  const r=R(t), hist=new Set();let H=0;
  function path(p,left){if(!left){let mask=0;free.forEach(([i,j],k)=>{mask|=arc(r,p[i],p[j])<<k;});hist.add(mask);H++;return;}
   for(let x=p.length?left&r[p.at(-1)]:left;x;x&=x-1){const q=x&-x;path(p.concat(31-Math.clz32(q)),left^q);}}
  path([],(1<<n)-1);A.equal(H%hist.size,0);
  for(const v of hist){A.equal(id[v],-1);id[v]=cls.length;}
  cls.push({r,aut:H/hist.size,d:r.map(x=>x.toString(2).replaceAll("0","").length)});
 }
 A.equal(BigInt(cls.length),U[n]);
 function blue(t){return free.every(([i,j],k)=>(t>>k&1)===(t>>ix.get((n-1-j)*n+n-1-i)&1));}
 let Z=new Map();for(let t=0;t<=L;t++){
  const i=id[t],j=id[t^L], k=Math.min(i,j)+","+Math.max(i,j);
  if(!Z.has(k))Z.set(k,[0,0]);Z.get(k)[blue(t)?0:1]++;
 }
 function countF(u,v){
  const p=[], X=u.r,Y=v.r, ds=u.d,dt=v.d;let blue=0,black=0,scoreUpper=0;
  function isBlue(path){
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
      if(arc(X,path[i],path[j])===arc(X,path[n-1-i],path[n-1-j]))return false;
    return true;
  }
  for(let s=0;s<n;s++)for(let t=0;t<n;t++)if(s!==t)
  for(let a=0;a<n;a++)if(ds[s]+dt[a]===n)
  for(let b=0;b<n;b++)if(a!==b&&ds[t]+dt[b]===n-2&&arc(X,s,t)!==arc(Y,a,b)){
    const pending=[], cand=[];
    for(let i=0;i<n;i++)if(i!==s&&i!==t)pending.push(i);
    for(let i=0;i<n;i++)if(i!==a&&i!==b)cand.push(i);
    let ways=1;
    for(let d=0;d<n;d++){
     const left=pending.filter(i=>ds[i]===d).length,right=cand.filter(i=>dt[i]===n-1-d).length;
     if(left!==right){ways=0;break;}ways*=Number(fa(left));}
    if(!ways)continue;
    scoreUpper+=ways;
    p[s]=a;p[t]=b;
    const seen=[s,t];
    function rec(k,used,O,I,nedge){
      if(k===pending.length){
       if(nedge!==n-1)return;
       const path=[s];while(O[path.at(-1)]!==-1)path.push(O[path.at(-1)]);
       A.equal(path.length,n);if(isBlue(path))blue++;else black++;return;
      }
      const x=pending[k];
      for(const y of cand)if(!(used&1<<y)&&ds[x]+dt[y]===n-1){
        const P=O.slice(),Q=I.slice();let ok=true,N=nedge;
        for(const w of seen)if(arc(X,x,w)===arc(Y,y,p[w])){
           const [i,j]=arc(X,x,w)?[x,w]:[w,x];
           if(i===t||j===s||P[i]!==-1||Q[j]!==-1){ok=false;break;}
           let z=j;while(z!==-1&&z!==i)z=P[z];
           if(z===i){ok=false;break;}
           P[i]=j;Q[j]=i;N++;
        }
        if(ok){p[x]=y;seen.push(x);rec(k+1,used|1<<y,P,Q,N);seen.pop();}
      }
    }
    rec(0,(1<<a)|(1<<b),Array(n).fill(-1),Array(n).fill(-1),0);
  }
  const div=u.aut*v.aut;A.equal(blue%div,0);A.equal(black%div,0);
  return [blue/div,black/div,scoreUpper];
 }
 const scoreEligible=[0,0], totals=[0,0];let rawCap=0;
 for(let i=0;i<cls.length;i++)for(let j=i;j<cls.length;j++){
   const [b,k,cap]=countF(cls[i],cls[j]);const v=Z.get(i+","+j)??[0,0], e=i===j?1:2;
   A.deepEqual([e*b,e*k],v);
   if(cap)scoreEligible[0]++;if(b+k)scoreEligible[1]++;
   rawCap+=cap;totals[0]+=v[0]/2;totals[1]+=v[1]/2;
 }
 A.deepEqual(totals,[2**(Math.floor((n-1)**2/4)-1),2**(m-1)-2**(Math.floor((n-1)**2/4)-1)]);
 return {n,classes:cls.length,classPairs:cls.length*(cls.length+1)/2,scoreEligible,lines:totals,rawCap};
}
const info=[3,4,5,6,7].map(census);console.log({info,a30:String(U[30]),c30:String(C[30]),strong30:String(S[30])});
const T=1000;let E=0,q=[];
for(let j=1;j<=T;j++){const x=0.7*j+Math.sin(j),b=Math.round(x-E/(4*j));E+=4*j*(b-x);
  A.ok(Math.abs(E)<=2*j+1e-7);A.ok(Math.abs(b-x)<=1);q.push(b);}

let mask=1n;for(let j=1;j<=63;j++){mask|=mask<<BigInt(j);A.equal(mask,(1n<<BigInt(1+j*(j+1)/2))-1n);}
