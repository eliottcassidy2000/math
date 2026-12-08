
"use strict";
const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function grid(q){
 const V=Array.from({length:2*q*q},(_,i)=>[Math.floor(i/(q*q)),Math.floor(i/q)%q,i%q]), A=V.map(()=>[]);
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  const [s,x,y]=V[i],[t,u,v]=V[j], d=(q+v-y)%q;
  if(s===t?x===u&&(d===s+1||d===q-s-1):(v-y-x*u)%q===0){A[i].push(j);A[j].push(i);}
 }
 return A;
}
const shell=(A,r)=>{const one=new Set(A[r]),two=new Set();for(const i of one)for(const j of A[i])if(j!==r&&!one.has(j))two.add(j);return [1,one.size,two.size,A.length-1-one.size-two.size];};
for(const q of [5,7,11,13,17,19]){
 const A=grid(q);
 for(let i=0;i<A.length;i++){
  eq(shell(A,i),[1,q+2,(q+2)*(q+1),(q+1)*(q-5)]);
  for(let j=i+1;j<A.length;j++){
   const cn=A[i].filter(x=>A[j].includes(x)).length;
   if(cn>1||(cn&&A[i].includes(j)))throw Error("short cycle");
  }
 }
}
const A=grid(5), NN=A[0], B=NN.map(i=>A[i].filter(v=>v!==0));
const match=(i,j,v)=>{const S=A[v].filter(x=>B[j].includes(x));eq(S.length,1);return S[0];};
const C=B.map((v,i)=>i?B[0].map(x=>match(0,i,x)):v);
const h=(i,j)=>i===j?C[i].map((_,x)=>x):C[i].map(x=>C[j].indexOf(match(i,j,x)));
const comp=(a,b)=>b.map(x=>a[x]);
let different=null;
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
 const S=[h(i,j),...B.flatMap((_,k)=>k===i||k===j?[]:[comp(h(k,j),h(i,k))])];
 for(let x=0;x<6;x++)eq(S.map(p=>p[x]).sort(),[0,1,2,3,4,5]);
 for(let k=0;k<B.length;k++)for(let l=k+1;l<B.length;l++) {
 const a=h(i,j),b=h(k,l);if(!different&&JSON.stringify(comp(a,b))!==JSON.stringify(comp(b,a)))different={i,j,k,l,a,b};
 }
}
if(!different)throw Error("expected named noncommuting return");
eq(NN.map(j=>A[j].filter(v=>v>0&&Math.floor(v/25)===Math.floor(j/25)).length),[1,1,2,2,2,2,2]);
let m=1,t=0;
const P=[];
for(let j=0;j<3;j++){[m,t]=[3*m+4*t,2*m+3*t];P.push([m+t,m+2*t]);}
eq(P,[[5,7],[29,41],[169,239]]);
const V=[432,509,505,465,480,456,129,256,64];
let N=[0,0,0,0];
function walk(w,s){if(w.length===9){const txt=w.join("");N[+txt.includes("24")+2*+txt.includes("30")]++;return;}for(let i=0;i<9;i++)if(!(s>>i&1)&&(!w.length||(V[w.at(-1)]>>i&1)))walk([...w,i],s|1<<i);}
walk([],0);eq(N,[27,6,6,2]);eq(N[0]*N[3]-N[1]*N[2],18);
console.log("PASS: affine sphere defects, marked transport routes, Pell candidates and two-contact determinant");
console.log(JSON.stringify({NN,B0:C[0],different}));
