"use strict";
const Vs=[4,6,8,12,20],As=[1,4,6,15,27],P=(V,A,n)=>n+(V-2)*n*(n-1)/2+A*n*(n-1)*(n-2)/6;
function dp(V,A,N){const a=[];for(let n=1;P(V,A,n)<=N;n++)a.push(P(V,A,n));let d=new Uint8Array(N+1).fill(255);d[0]=0; for(let i=1;i<=N;i++)for(let v of a){if(v>i)break;if(d[i]>d[i-v]+1)d[i]=d[i-v]+1;}return d;}
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

function req(x){if(!x)throw Error("check failed");}
function eq(a,b){req(JSON.stringify(a)===JSON.stringify(b));}
const N=65537,ds=Vs.map((v,i)=>dp(v,As[i],N));
const primeTargets=[3,5,17,257,65537];
const primeReads=primeTargets.map(p=>ds.map(d=>d[p]));
eq(primeReads,[[3,3,3,3,3],[2,5,5,5,5],[5,7,3,6,17],[4,4,5,3,8],[4,4,3,4,5]]);
eq(ds.slice(0,3).map((d,i)=>d.indexOf(Vs[i]+1)),[17,17,23]);
const exceptions=Vs.map((v,i)=>[...ds[i].slice(0,P(v,As[i],4))].map((l,n)=>[n,l]).filter(([n,l])=>l>v+1));
eq(exceptions,[[],[],[],[[47,14],[83,14],[94,14],[95,15],[119,14]],[[79,22]]]);
const tors=[[5,6,1],[1,2,1],[1,3,2],[1,4,1],[1,6,3],[1,12,3],[1,18,2],[1,24,2]];
const groups={};
for(let [p,q,k] of tors){const b=1+Math.floor(24*p/q);groups[b]=(groups[b]??0)+k;}
eq([21,13,9,7,5,3,2].map(x=>groups[x]),[1,1,2,1,3,3,4]);
req(Object.entries(groups).reduce((a,[b,k])=>a+Number(b)*k,0)===91);
function gcd(a,b){return b?gcd(b,a%b):a;}
for(let i=0;i<Vs.length;i++){
 const V=Vs[i],A=As[i],mod=gcd(V-2,A);
 for(let t=1;t<=150;t++){
  const f=(u)=>P(V,A,u);
  req((f(t)-t)%mod===0);
  req(f(t+3)-3*f(t+2)+3*f(t+1)-f(t)===A);
  req(f(t+2)-2*f(t+1)+f(t)===V-2+A*t);
 }
}
const R=[2,4,9,19,7],states=[];
for(let m=0;m<4;m++){
 let A=R.slice();for(const [j,u,v] of [[1,0,1],[2,0,3]])if(m&j){A[u]^=1<<v;A[v]^=1<<u;}
 states.push(h(A));
}
eq(states,[9,5,13,11]);
console.log({primeTargets,primeReads,groups,exceptions,states});
