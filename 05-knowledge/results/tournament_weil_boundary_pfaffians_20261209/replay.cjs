'use strict';
const range=n=>Array.from({length:n},(_,i)=>i);
const eq=(a,b)=>{if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));};
const ok=(a,m)=>{if(!a)throw Error(m||'check failed');};
const sum=a=>a.reduce((x,y)=>x+y,0);
function signs(n,b){let S=range(n).map(()=>Array(n).fill(0)), k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=b>>k++&1?1:-1;S[j][i]=-S[i][j];}return S;
}
function paley(p){const q=new Set(range((p-1)/2).map(x=>(x+1)**2%p));return range(p).map(i=>range(p).map(j=>i===j?0:q.has((j-i+p)%p)?1:-1));}
const pop=x=>x.toString(2).replace(/0/g,'').length;
function pf(A){
 const M=new Map([[0,1]]);
 function f(s){if(M.has(s))return M.get(s);
  const b=s&-s,i=31-Math.clz32(b);let v=0,j0=1;s^=b;
  for(let z=s;z;z&=z-1){const h=z&-z,j=31-Math.clz32(h);v+=j0*A[i][j]*f(s^h);j0=-j0;}
  M.set(s|b,v);return v;
 }return f;
}
const border=(S,a)=>[...S.map((r,i)=>[...r,a[i]]),[...a.map(x=>-x),0]];
function HP(S){
 const n=S.length,N=1<<n, H=new Int32Array(N),D=new Int32Array(N*n);H[0]=1;
 for(let s=1;s<N;s++)for(let v=0;v<n;v++)if(s>>v&1){
  const t=s^(1<<v);let c=0;if(!t)c=1;else for(let u=0;u<n;u++)if(t>>u&1&&S[v][u]===1)c+=D[t*n+u];
  D[s*n+v]=c;H[s]+=c;
 }return H;
}
function mul(A,B){
 const C=A.map(()=>0);
 for(let a=0;a<A.length;a++)if(A[a])for(let b=0;b<B.length;b++)if(!(a&b)&&B[b])C[a|b]+=A[a]*B[b];
 return C;
}
function sectors(S){
 const n=S.length,N=1<<n, p=pf(S),q=pf(border(S,Array(n).fill(1))),P=range(N).map(s=>pop(s)%2?0:p(s)**2),Q=range(N).map(s=>pop(s)%2?q(s|N)**2:0);
 return [P,Q];
}
function gram(S){return S.map((_,i)=>S.map((_,j)=>S.reduce((v,r)=>v+r[i]*r[j],0)));}
function def(S,P,Q){
 const n=S.length,r=(n-1)/2;
 const a=r*(r-1)/2*n*n-sum(P.filter((x,s)=>pop(s)===4));
 const b=n*n*(n-1)/2-sum(Q.filter((x,s)=>pop(s)===3));
 const G=gram(S);
 eq(sum(G.flatMap((row,i)=>row.map((g,j)=>(g-(i===j?n-1:-1))**2))),4*a+2*b);
 eq(sum(S.map(r=>sum(r)**2)),b);ok(a>=0&&b>=0);return [a,b];
}
function decode(S){
 const n=S.length,K=range(n).map(()=>Array(n).fill(0));
 if(n<2)return K;
 K[0][1]=S[0][1];K[1][0]=-K[0][1];
 function probe(i,k,j){
  let a=range(n).map(u=>+(u===i||u===j)),f=pf(border(S,a)),q=f((1<<n)|(1<<i)|(1<<j)|(1<<k))**2;
  ok(q===0||q===4);return q/2-1;
 }
 for(let j=2;j<n;j++){K[0][j]=probe(1,0,j)*K[1][0];K[j][0]=-K[0][j];}
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){K[i][j]=probe(0,i,j)*K[0][i];K[j][i]=-K[i][j];}
 return K;
}
function check(S){
 const [P,Q]=sectors(S), H=Array.from(HP(S)).map((h,s)=>h*2**pop(s));
 eq(mul(H,P.map((p,i)=>p-Q[i])),P.map((p,i)=>p+Q[i]));
 eq(decode(S),S);
 if(S.length%2)def(S,P,Q);
}
for(const n of [3,5])for(let b=0;b<2**(n*(n-1)/2);b++)check(signs(n,b));
for(let b=0;b<64;b++)check(signs(4,b));
const A=paley(7);check(A);eq(def(A,...sectors(A)),[0,0]);
const switched=A.map((r,i)=>r.map((x,j)=>(+(i===0)+ +(j===0))===1?-x:x));
eq(def(switched,...sectors(switched)),[0,24]);
const C=range(5).map(i=>range(5).map(j=>i===j?0:(j-i+5)%5<=2?1:-1));
eq(def(C,...sectors(C)),[20,0]);
const sw=gram(switched)[0].map((x,i)=>i?-x:1), F=switched.map((r,i)=>r.map((x,j)=>x*sw[i]*sw[j]));eq(F,A);
// Exact rational probes (the proof permits complex variables too).
function gcd(x,y){while(y)[x,y]=[y,x%y];return x<0n?-x:x;}
function Qint(n,d=1){n=BigInt(n);d=BigInt(d);const g=gcd(n,d);if(d<0n){n=-n;d=-d;}return [n/g,d/g];}
const plus=(a,b)=>Qint(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const times=(a,b)=>Qint(a[0]*b[0],a[1]*b[1]);
const inv=a=>Qint(a[1],a[0]);
const neg=a=>[-a[0],a[1]];
const sub=(a,b)=>plus(a,neg(b));
const div=(a,b)=>times(a,inv(b));
function solve(A,b){
 A=A.map((r,i)=>[...r,b[i]]);
 const n=b.length;for(let i=0;i<n;i++){
  const d=A[i][i];ok(d[0]!==0n);
  for(let k=i;k<=n;k++)A[i][k]=div(A[i][k],d);
  for(let j=0;j<n;j++)if(j!==i){const t=A[j][i];for(let k=i;k<=n;k++)A[j][k]=sub(A[j][k],times(t,A[i][k]));}
 }return A.map(r=>r[n]);
}
const dot=(x,y)=>x.reduce((v,u,i)=>plus(v,times(u,y[i])),Qint(0));
for(const S of [signs(3,2),C,A,switched])for(let k=1;k<=5;k++){
 const n=S.length,a=range(n).map(i=>Qint(2*i-k)),x=range(n).map(i=>Qint(i+k,i+1)),z=range(n).map(i=>Qint(2*i+3,k+i));
 const B=y=>S.map((r,i)=>r.map((s,j)=>i===j?inv(y[i]):Qint(-s)));
 const X=solve(B(x),a),Y=solve(B(z),a),w=X.map((u,i)=>div(u,x[i])),v=Y.map((u,i)=>div(u,z[i]));
 eq(plus(dot(a,X),dot(a,Y)),dot(w,v.map((u,i)=>times(u,plus(x[i],z[i])))));
 ok(dot(a,X)[0]>0n);
 const BX=B(x),R=BX.slice(1).map(r=>r.slice(1)),b=BX[0].slice(1),c=BX.slice(1).map(r=>r[0]);
 const sc=sub(BX[0][0],dot(b,solve(R,c)));
 const ra=sub(a[0],dot(b,solve(R,a.slice(1))));
 eq(div(ra,sc),X[0]);ok(sc[0]>0n);
}

for(const [p,B] of [[5,2],[13,2],[29,2],[37,6],[53,2],[101,10]]){
 let log;
 for(let g=2;g<p;g++){
   let m=new Map,x=1;for(let j=0;j<p-1;j++){m.set(x,j);x=x*g%p;}
   if(m.size===p-1){log=m;break;}
 }
 const S=range(p).map(i=>range(p).map(j=>i===j?0:log.get((j-i+p)%p)%4<2?1:-1));
 const U=(i,j)=>i===j?0:log.get((j-i+p)%p)%2?-1:1;
 let a=0,b=0;
 for(let x=2;x<p;x++){
   let t=(log.get(x)+log.get((1-x+p)%p))%4;
   a+=(t===0?1:t===2?-1:0);b+=(t===1?1:t===3?-1:0);
 }
 eq(a*a+b*b,p);eq(Math.abs(b),B);
 const G=gram(S);
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)eq(G[i][j],(i===j?p-1:-1)-b*U(i,j));
}
console.log('Boundary Pfaffians, marked decoder, exact norm defects and rational positive kernel passed.');
