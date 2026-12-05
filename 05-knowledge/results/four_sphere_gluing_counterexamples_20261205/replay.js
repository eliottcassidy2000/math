"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const m=x=>(x%101+101)%101;
const inv=x=>{x=m(x);for(let i=1;i<101;i++)if(m(x*i)===1)return i;throw Error("zero inverse")};
const div=(x,y)=>m(x*inv(y));
const L=(...terms)=>new Map(terms.map(([k,c])=>[k,m(c)]).filter(x=>x[1]));
function plus(a,b){const r=new Map(a);for(const [k,c] of b)r.set(k,m((r.get(k)??0)+c));return new Map([...r].filter(x=>x[1]));}
const z=(a,c)=>L(...[...a].map(([k,v])=>[k,c*v]));
function mul(a,b){let r=L();for(const [k,c] of a)for(const [l,d] of b)r=plus(r,L([k+l,c*d]));return r}
const prod=(...a)=>a.reduce(mul,L([0,1]));const sum=(...a)=>a.reduce(plus,L());const C=a=>L([0,a]);
function MInv(q){const d=inv(q-inv(q));return [m(-inv(q)*d),m(q*d),m(-d),d]}
const c=div(5,2), Q=3, H=2;
const x0=div(2,4-c*c),y0=div(c*x0,2),b0=m(x0-2-(x0*x0+y0*y0+c*c-c*x0*y0-4));
const [a,b,g,e]=MInv(2);
const x=L([1,a],[0,x0],[-1,b*b0]),y=L([1,g],[0,y0],[-1,e*b0]);
const Cq=m(Q+inv(Q)), B=sum(z(y,inv(H)),C(-2*inv(H)-Cq*Cq+4)), A=sum(prod(x,x),C(-4));
const [al,be,ga,ep]=MInv(Q);
const a4=z(A,al*al),a3=C(4*ga),a2=sum(z(prod(A,B),2*al*be),z(A,-4),C(-8)),a1=z(B,4*ep),a0=z(prod(A,B,B),be*be);
const I=sum(z(prod(a4,a0),12),z(prod(a3,a1),-3),prod(a2,a2));
const J=sum(z(prod(a4,a2,a0),72),z(prod(a3,a2,a1),9),z(prod(a4,a1,a1),-27),z(prod(a0,a3,a3),-27),z(prod(a2,a2,a2),-2));
function asPoly(A,s,d){assert([...A.keys()].every(k=>k+s>=0&&k+s<=d),"Laurent bounds");return Array.from({length:d+1},(_,j)=>A.get(j-s)??0);}
const IP=asPoly(I,6,12),JP=asPoly(J,9,18);
assert([...IP].reverse().join()==="85,12,91,90,95,24,23,10,48,63,72,8,22","I");
assert([...JP].reverse().join()==="33,26,59,82,57,1,45,98,16,62,96,56,65,97,57,61,0,42,77","J");
function rem(a,b){a=[...a];while(a.length>=b.length){const d=a.length-b.length,r=div(a.at(-1),b.at(-1));for(let i=0;i<b.length;i++)a[d+i]=m(a[d+i]-r*b[i]);while(a.length&&a.at(-1)===0)a.pop()}return a}
let v=JP,w=IP,lc=[];while(w.length){lc.push(w.at(-1));[v,w]=[w,rem(v,w)]};assert(v.length===1&&lc.join()==="85,57,17,70,26,75,64,5,31,58,93,49,75","coprime");
function test(p){const n=p.length, P=p.map(j=>Array.from({length:n},(_,i)=>Number(i===j)));
const U=P.map((r,i)=>r.map((_,j)=>i===j?0:P[i][j]+P[j][i]-P[i][i]-P[j][j]));
const t=P.reduce((s,r,i)=>s+r[i],0);let T=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)T+=t+U[i][j];
const tt=(T-n)/(n*(n-3)/2);assert(tt===t,"recover trace");
const D=U.map(r=>(2-tt-r.reduce((s,x)=>s+x,0))/n);
const K=P.map((r,i)=>r.map((v,j)=>v-P[j][i]));
const F=P.map((r,i)=>r.map((_,j)=>i===0||j===0?0:K[0][i]+K[i][j]+K[j][0]));
const V=F.map(r=>r.reduce((s,x)=>s+x,0)/n);
assert(P.every((r,i)=>r.every((x,j)=>x===(i===j?D[i]:(U[i][j]+D[i]+D[j]+F[i][j]-V[i]+V[j])/2))),"trace probe reconstruction")}
for(let n of [4,5,7,56])for(let s=0;s<n;s++){test(Array.from({length:n},(_,i)=>(n+s-i)%n));test(Array.from({length:n},(_,i)=>(i+s)%n));}
console.log(JSON.stringify({quarticGcdDegree:v.length-1,quarticRationalFunctionDegree:36,traceProbeCount56:55**2}));