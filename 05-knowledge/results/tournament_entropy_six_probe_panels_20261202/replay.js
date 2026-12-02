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

const {m,ts}=table(6);
const hs=new Set(),qs=new Set(),cs=new Set(),census={height:0,profile:0,cycles:0};
const mask=t=>t.C.reduce((a,b,i)=>a|(b<<i),0);
const pop=new Uint8Array(1<<20);for(let s=1;s<pop.length;s++)pop[s]=pop[s>>1]+(s&1);
for(const v of m.values()){
 const h=new Set(v.map(t=>t.h)),q=new Set(v.map(t=>[t.h,pop[mask(t)]].join())),c=[...new Set(v.map(mask))];
 check(c.length<=2,'one adaptive probe suffices for every cyclic deck');
 if(c.length===2){cs.add(c[0]^c[1]);census.cycles++;}
 if(q.size===2){qs.add(c[0]^c[1]);census.profile++;}else check(q.size===1,'two possible profiles at most');
 if(h.size===2){hs.add(c[0]^c[1]);census.height++;}else check(h.size===1,'two possible heights at most');
}
check(hs.size===20&&cs.size===95&&census.height===120&&census.profile===120&&census.cycles===1080,'fibre census');
check([...hs].every(x=>qs.has(x)),'same fixed measurement masks for height and profile');
const triangleMasks=ts.map(t=>t.reduce((s,i)=>s|(1<<i),0));
for(const a of triangleMasks){
 const d=triangleMasks.reduce((s,b,j)=>s|((b&a&&((b&a)&((b&a)-1)))?1<<j:0),0);
 check(hs.has(d),'height difference hypergraph is a majority family');
}
function optimum(M){
 let opt=[],k=21;const a=[...M];
 for(let s=1;s<pop.length;s++)if(pop[s]<=k&&a.every(u=>s&u)){
  if(pop[s]<k){k=pop[s];opt=[];}opt.push(s);
 }
 return opt;
}
const p=optimum(hs),q=optimum(cs);
check(p.length===10&&p.every(s=>pop[s]===2&&triangleMasks.filter((_,i)=>s>>i&1).reduce((a,b)=>a|b,0)===63),'two complementary fixed triples');
function* pairings(s){
 if(!s.length){yield [];return;}
 for(let i=1;i<s.length;i++)for(let p of pairings(s.filter((_,j)=>j!==0&&j!==i)))yield [[s[0],s[i]],...p];
}
const expected=new Set();
for(const p of pairings([0,1,2,3,4,5]))for(let step of [1,2]){
 let s=0;
 for(let i=0;i<3;i++)for(let x of p[(i+step)%3]){
  const t=[...p[i],x].reduce((s,x)=>s|(1<<x),0);s|=1<<triangleMasks.indexOf(t);
 }
 expected.add(s);
}
check(expected.size===30&&q.length===30&&q.every(s=>pop[s]===6&&expected.has(s)),'three-pair directed-triangle panels');
let t=1,o=0;do{t=t*35%37;o++;}while(t!==1);
check(o===36,'minus two has order 36 mod 37');
console.log(JSON.stringify({tables:m.size,...census,heightMasks:hs.size,cycleMasks:cs.size,fixedHeight:p.length,fixedTopology:q.length}));
