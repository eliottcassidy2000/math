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

 const bits=x=>{const a=[];for(;x;x&=x-1)a.push(31-Math.clz32(x&-x));return a;};
 const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const full=(1<<n)-1;
 const stats=[{expanded:0,forcedFails:0,degreeKills:0,hits:0},{expanded:0,forcedFails:0,degreeKills:0,hits:0}];
 function dm(u,v,X,Y){
  const f=Array(n).fill(0);
  for(const i of bits(X))f[u.d[i]]++;
  for(const j of bits(Y))f[n-1-v.d[j]]--;
  let a=-1;
  for(let i=0;i<n;i++)if(f[i]){
   if(a!==-1 || f[i]!==1 || f[i+1]!==-1)return -2;
   a=i;f[i+1]=0;
  }
  return a;
 }
 function check(i,j,local){
  const u=cls[i],v=cls[j], X=u.r,Y=v.r;
  const cache=new Map(),st=stats[local];
  function step(x,y,C){
    if(!C.length)return 1;
    const key=x+"."+y+"/"+C.map(e=>e.join(",")).sort().join(";");
    if(cache.has(key)){st.hits++;return cache.get(key);}
    const m=C.reduce((s,[a])=>s+pc(a),0);
    let terminal=-1, d=-1;
    if(local){
     for(const [i,[a,b]] of C.entries()){
      const k=dm(u,v,a,b);
      if(k===-2 || (k>=0&&terminal!==-1)){st.degreeKills++;cache.set(key,0);return 0;}
      if(k>=0){terminal=i;d=k;}
     }
     if(terminal===-1){st.degreeKills++;cache.set(key,0);return 0;}
    }
    st.expanded++;
    const D=[];
    let flag=-1,c1=-1,c2=-1,A0=0,B1=0;
    for(const [i,[a,b]] of C.entries()){
      const ap=a&X[x],am=a^ap,bp=b&Y[y],bm=b^bp;
      const debt=pc(ap)-pc(bm);
      if(debt!==0){
       if(debt!==1||flag!==-1){st.forcedFails++;cache.set(key,0);return 0;}
       flag=i;A0=ap;B1=bp;c1=D.length;c2=D.length+1;
      }
      if(ap||bm)D.push([ap,bm]);if(am||bp)D.push([am,bp]);
    }
    if(flag===-1){st.forcedFails++;cache.set(key,0);return 0;}
    let out=0;
    for(const r of bits(A0))for(const s of bits(B1)){
      const check=u.d[r]+v.d[s];
      if(m===1){if(check===n-2&&(!local||(flag===terminal&&u.d[r]===d)))out++;continue;}
      if(check!==n-1)continue;
      const E=D.slice();
      E[c1]=[D[c1][0]^(1<<r),D[c1][1]];
      E[c2]=[D[c2][0],D[c2][1]^(1<<s)];
      out+=step(r,s,E.filter(([a])=>a));
    }
    cache.set(key,out);return out;
  }
  let out=0;
  for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(u.d[x]+v.d[y]===n){
    let a=full^(1<<x),b=full^(1<<y);
    if(dm(u,v,a,b)>=0)out+=step(x,y,[[a,b]]);
  }
  return out;
 }
 function inv(r){
   const M=[];
   function go(mask,p,f){
     if(!mask){
       for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(arc(r,i,j)===arc(r,p[i],p[j]))return;
       M.push(p.slice());return;
     }
     const i=31-Math.clz32(mask&-mask),b=mask^(1<<i);
     if(f){p[i]=i;go(b,p,0);}
     for(const j of bits(b)){p[i]=j;p[j]=i;go(b^(1<<j),p,f);}
   }
   go(full,Array(n).fill(-1),n&1);return M;
 }
 for(const p of cls)p.anti=inv(p.r);
 function checkBlue(i,j){
  const X=cls[i].r,Y=cls[j].r;let count=0;
  function both(a,b,c,d){return arc(X,a,c)&&arc(Y,b,d);}
  function opp(a,b,c,d){return arc(X,a,c)!==arc(Y,b,d);}
  for(const s of cls[i].anti)for(const t of cls[j].anti){
   const cache=new Map();
   function split(C,a,b){
    const D=[];for(const [x,y] of C){
      const z=x&X[a],w=y&Y[b],xx=x^z,yy=y^w;
      if(pc(z)!==pc(yy))return null;
      if(z)D.push([z,yy]);if(xx)D.push([xx,w]);
    }return D;
   }
   function go(a,b,C,m){
    const key=a+"."+b+"/"+C.map(e=>e.join(",")).sort().join(";");
    if(cache.has(key))return cache.get(key);
    let out=0;
    for(const [A0,B0] of C)for(const u of bits(A0))for(const v of bits(B0)){
      if(a!==-1 && !both(a,b,u,v))continue;
      const x=s[u],y=t[v];
      if(m===1){if(x===u&&y===v&&(a===-1||both(u,v,s[a],t[b])))out++;continue;}
      if(x===u||y===v||!C.some(([g,h])=>(g&1<<x)&&(h&1<<y)))continue;
      if(a!==-1&&(!both(x,y,s[a],t[b])||!opp(a,b,x,y)||!opp(u,v,s[a],t[b])))continue;
      if(m===2){if(both(u,v,x,y))out++;continue;}
      if(!opp(u,v,x,y))continue;
      let D=[];
      for(const [g,h] of C){const G=g&~((1<<u)|(1<<x)),H=h&~((1<<v)|(1<<y));if(G)D.push([G,H]);}
      if(a!==-1){D=split(D,a,b);if(!D)continue;D=split(D,s[a],t[b]);if(!D)continue;}
      out+=go(u,v,D,m-2);
    }
    cache.set(key,out);return out;
   }
   count+=go(-1,-1,[[full,full]],n);
  }
  return count;
 }
 for(let i=0;i<cls.length;i++)for(let j=i;j<cls.length;j++){
   const v=Z.get(i+","+j)??[0,0], d=cls[i].aut*cls[j].aut, f=i===j?1:2;
   const b=checkBlue(i,j);
   A.equal(f*b,d*v[0]);
   for(let l=0;l<2;l++)A.equal(f*check(i,j,l),d*(v[0]+v[1]));
 }
 return {n,classes:cls.length,stats};
}
for(let n=3;n<=7;n++)console.log(census(n));
