"use strict";
const ok=(v,m)=>{if(!v)throw Error(m);};
function field(n,mask){
 const d=1<<n,X=Array.from({length:d},(_,i)=>i);
 const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>>=1;a<<=1;if(a&d)a^=d|mask;}return c;};
 const T=X.map(a=>Uint16Array.from(X,b=>mul(a,b)));
 const frob=(a,e)=>{for(let i=0;i<e;i++)a=T[a][a];return a;};
 for(const a of X)ok(frob(a,n)===a&&(a===0||T[a].includes(1)),"field");
 return {d,X,T,frob};
}
const {d:Q,X,T,frob}=field(8,0x1b), q=2n,D=BigInt(Q);
function count3(i,j){
 const R=Array(9).fill(0n),K=X.map(x=>frob(x,i)),L=X.map(x=>frob(x,j));
 for(const monic of [0,1])for(const a of X)for(const b of X){
  const u=T[a],v=T[b];let z=1;
  for(let x=1;x<Q;x++)z+=!(u[K[x]]^v[x]^(monic?L[x]:0));
  const k=Math.log2(z);
  ok(Number.isInteger(k),"kernel dimension");
  R[k]+=monic?D-1n:1n;
 }
 return R;
}
function gb(q,n,j){
 if(j<0||j>n)return 0n;
 let a=1n,b=1n;
 for(let k=0;k<j;k++){a*=q**BigInt(n-k)-1n;b*=q**BigInt(j-k)-1n;}
 ok(a%b===0n,"Gaussian coefficient");
 return a/b;
}
function inv(c,n,k){
 let a=0n;
 for(let j=0;j<=n;j++)a+=gb(c,n,j)*(j%2?-1n:1n)*c**BigInt(j*(j-1)/2)*D**BigInt(Math.max(k-j,0));
 return a;
}
function dual5(z){
 let s=0n;
 for(let d=0;d<9;d++){
  let a=(d%2?-1n:1n)*q**28n;
  for(let i=1;i<=d;i++)a*=q**BigInt(i)-1n;
  s+=a*z[d];
 }
 ok(s%D**3n===0n,"dual integrality");return s/D**3n;
}
const A=count3(1,2), B=count3(1,3), C=count3(1,4), E=count3(2,4), I=count3(3,6);
ok(A.every((v,i)=>v===I[i]),"generator progression");
const H3=2n*(D-1n)**2n, H4=(D-1n)*(q**4n+1n);
for(const [z,r,H] of [[B,3,H3],[C,4,H4]]){
 const g=gb(q,r,1),h=gb(q,r,2);
 const diff=[g-1n-q*h,(q+1n)*h-g,-h,0n,0n,0n,0n,0n,0n];diff[r]=1n;
 ok(z.every((v,i)=>v===A[i]+diff[i]*H),"defect histogram");
}
ok(B[0]===inv(q,8,3)-q**3n*H3,"013 inverse count");
ok(C[0]===inv(q,8,3)-q**3n*(q*q+q+1n)*H4,"014 inverse count");
ok(dual5(A)===inv(q,8,5),"dual progression");
ok(dual5(B)===dual5(A)-q**10n*H3,"dual 013");
ok(dual5(C)===dual5(A)+q**10n*(q**4n-gb(q,4,3))*H4,"dual 014");
ok(E[0]===inv(q*q,4,3),"quadratic progression inversion");
const K=field(4,3),t=BigInt(K.d),sq=K.X.map(u=>K.T[u][u]);
const gl=(t*t-1n)*(t*t-t);
const f1=(t-1n)*t*t*(t-(t-1n)/(q-1n))+t*(t-1n)**2n;
const f2=t**4n-(t*t-1n)/(q-1n)*t*t+q*gl/((q*q-1n)*(q*q-q));
let n1=0n,n2=0n;
for(const a of K.X)for(const b of K.X)for(const c of K.X)for(const d of K.X){
 let bad1=false,bad2=false;
 for(const u of K.X)for(const v of K.X){
  if(!u&&!v)continue;
  const l=K.T[a][u]^K.T[b][v]^sq[u];
  if(l)continue;
  const r=K.T[c][u]^K.T[d][v];
  if(!r)bad1=true;
  if(r===sq[v])bad2=true;
 }
 if(!bad1)n1++;
 if(!bad2)n2++;
}
ok(f1===n1&&f2===n2,"literal rank-one and rank-two semilinear charts");
const n0145=gl+((t*t-1n)**2n/(t-1n))*f1+gl*f2;
console.log(JSON.stringify({counts3:[A,B,C,E,I].map(z=>String(z[0])),
 counts5:[A,B,C,E,I].map(z=>String(dual5(z))),rankOne:String(n1),rankTwo:String(n2),n0145:String(n0145)}));
