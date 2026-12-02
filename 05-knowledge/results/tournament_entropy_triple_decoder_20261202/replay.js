'use strict';

function rank(rows,n) {
 rows=rows.slice();let k=0;
 for(let j=0;j<n;j++){
  let a=k;while(a<rows.length&&!(rows[a]>>j&1))a++;
  if(a===rows.length)continue;
  [rows[a],rows[k]]=[rows[k],rows[a]];
  for(let i=k+1;i<rows.length;i++)if(rows[i]>>j&1)rows[i]^=rows[k];
  k++;
 }
 return k;
}
function cuts(A,S,balanced){
 const n=A.length,N=(1<<n)-1,T=N^S,L=[],R=[];
 for(let i=0;i<n;i++)(S>>i&1?L:R).push(i);
 if(!L.length||!R.length)return 0;
 if(!balanced)return rank(L.map(i=>A[i]&T),n)+rank(R.map(i=>A[i]&S),n);
 return rank(L.slice(1).map(i=>{
  let x=(A[i]^A[L[0]])&T;
  if(x>>R[0]&1)x^=T;return x;
 }),n);
}
function H(A){
 const n=A.length,M=1<<n,E=new Float64Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){
  const a=E[m*n+i];if(!a)continue;
  if(m===M-1)h+=a;
  for(let f=A[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=a;}
 }
 return h;
}
function board(n,b){
 const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b>>>=1)if(b&1)A[i]|=1<<j;else A[j]|=1<<i;return A;
}
function strong(A){let N=(1<<A.length)-1;for(let i=0;i<A.length;i++){let f=1<<i,g;do{g=f;A.forEach((r,j)=>{if(f>>j&1)f|=r;});}while(g!==f);if(f!==N)return false;}return true;}

const check=(x,m)=>{if(!x)throw Error(m);};
const key=A=>Array.from({length:(1<<(A.length-1))-1},(_,i)=>cuts(A,i+1,false)).join();
const triples=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>[i,j,k]))).flat(2).filter(([i,j,k])=>i<j&&j<k);
const tri=(A,i,j,k)=>(A[i]>>j&1)===(A[j]>>k&1)&&(A[j]>>k&1)===(A[k]>>i&1);
function table(n){
 const ts=triples(n),m=new Map;
 for(let b=0;b<2**(n*(n-1)/2);b++){
  const A=board(n,b),k=key(A),h=H(A);
  const v=m.get(k)||[];v.push({A,h,C:ts.map(t=>Number(tri(A,...t)))});m.set(k,v);
 }
 return {m,ts};
}
function triRank(A,S){
 let ids=0;for(let i of S)ids|=1<<i;
 return rank(S.map(i=>A[i]&ids),A.length);
}
for(let n=2;n<=5;n++){
 const {m}=table(n);for(let v of m.values())check(new Set(v.map(q=>q.h)).size===1,'no smaller ambiguity');
}
const {m,ts}=table(6),A=[32,29,17,5,9,30],B=[28,33,18,6,10,29],C=[36,17,2,7,13,30];
let n=0;
for(let v of m.values()){
 const totals=[...new Set(v.map(q=>q.h))].sort((a,b)=>a-b);
 if(totals.length===1)continue;
 n++;check(totals.join()==='27,33','the only ambiguous heights');
 const y=ts.findIndex((_,i)=>[0,1].every(b=>new Set(v.filter(t=>t.C[i]===b).map(t=>t.h)).size===1));
 check(y>=0&&v.every(x=>triRank(x.A,ts[y])===2+x.C[y]),'one entropy probe resolves the full entropy class');
 const h27=new Set(v.filter(t=>t.h===27).map(t=>t.C.reduce((a,b)=>a+b,0)));
 const h33=new Set(v.filter(t=>t.h===33).map(t=>t.C.reduce((a,b)=>a+b,0)));
 check([...h27].every(x=>!h33.has(x)),'triangle count also resolves the fibre');
}
check(m.size===14542&&n===120,'labelled census');
check(key(A)===key(B)&&m.get(key(A)).length===8&&triRank(A,[0,1,2])===2&&triRank(B,[0,1,2])===3,'canonical pair');
check([A,C,B].map(H).join()==='27,31,33'&&m.get(key(C)).every(x=>x.h===31),'31 has its own height class');
function cycles(A,k){
 const L=[];
 for(let s=1;s<(1<<A.length);s++){
  if(s.toString(2).replace(/0/g,'').length!==k)continue;
  const i=31-Math.clz32(s&-s);
  function walk(v,t){
   if(!t){if(A[v]>>i&1)L.push(s);return;}
   for(let r=A[v]&t;r;r&=r-1){const j=31-Math.clz32(r&-r);walk(j,t^(1<<j));}
  }
  walk(i,s^(1<<i));
 }
 return L;
}
for(let R of [A,C,B]){
 const c=cycles(R,3),f=cycles(R,5).length;let d=0;
 for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++)if(!(c[i]&c[j]))d++;
 check(H(R)===1+2*c.length+2*f+4*d,'pack decomposition');
 console.log(JSON.stringify([H(R),c.length,f,d]));
}
console.log('14,542 labelled entropy tables; 120 need exactly one extra adaptive triple probe.');
