'use strict';
const ck=(x,m='check')=>{if(!x)throw Error(m)};
const eq=(a,b)=>ck(String(a)===String(b),String(a)+' != '+String(b));
const range=n=>Array.from({length:n},(_,i)=>i);
function perms(w){if(!w.length)return [[]];return w.flatMap((u,j)=>perms(w.filter((_,i)=>i!==j)).map(v=>[u,...v]));}
const pop=k=>k.toString(2).replace(/0/g,'').length;
function fixedOrientations(k,center){
 const n=2*k+center,phys=[],tau=i=>i===2*k?i:i^1, reverse=(i,j)=>[Math.min(i,j),Math.max(i,j)];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const [u,v]=reverse(tau(i),tau(j));if(i*n+j<=u*n+v)phys.push([i,j]);
 }
 let rows=[];
 for(let x=0;x<2**phys.length;x++){
   let A=Array(n).fill(0);
   for(const [p,[i,j]] of phys.entries()){
    let [a,b]=x>>p&1?[i,j]:[j,i];A[a]|=1<<b;A[tau(b)]|=1<<tau(a);
   }
   let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e^=A[i]>>j&1;
   if(e===0)rows.push(A);
 }
 return rows;
}
for(let k of [1,2,3]){
 const G=perms(range(k)).flatMap(p=>range(2**k).filter(x=>pop(x)%2===0).map(x=>p.flatMap((q,i)=>[2*q+(x>>i&1),2*q+((x>>i&1)^1)])));
 for(let z of [0,1]){
  const n=2*k+z,A=fixedOrientations(k,z);
  const counts=G.map(g=>A.filter(A=>range(n).every(i=>range(n).every(j=>{
   const a=i===2*k?i:g[i],b=j===2*k?j:g[j];return (A[i]>>j&1)===(A[a]>>b&1);
  }))).length);
  const sum=counts.reduce((a,b)=>a+b,0);
  eq(sum/G.length,[[1,2],[2,8],[12,88]][k-1][z]);
  if(k===3){eq([G.length,A.length,sum],z?[24,2048,2112]:[24,256,288]);eq(counts.filter(c=>c>0&&c!==A.length).length,8);}
 }
}
function factorial(k){let q=1n;for(let i=2;i<=k;i++)q*=BigInt(i);return q;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function F(k,b){
 const f=factorial(k);let r=0n;
 function rec(k0,lb,parts){
  if(k0===0){
   let d=0,z=1n,h={};for(let i=0;i<parts.length;i++){let a=parts[i];z*=BigInt(a);h[a]=(h[a]||0)+1;for(let j=0;j<i;j++)d+=gcd(a,parts[j]);}
   for(const m of Object.values(h))z*=factorial(m);
   r+=(f/z)*2n**BigInt(k+2*d+(b-1)*parts.length);return;
  }for(let i=lb;i<=k0;i+=2)rec(k0-i,i,[...parts,i]);
 }rec(k,1,[]);ck(r%f===0n);return r/f;
}
for(let b=0;b<=6;b++)eq(F(3,b),(32n*8n**BigInt(b)+4n*2n**BigInt(b))/3n);
const v2=q=>q%2n?0:1+v2(q/2n);
for(let k=1;k<=20;k++){
 const A=F(k,0),B=F(k,1);
 if(k%2){eq(v2(A),k-1);eq(v2(B),k);}
 else if(k>=4)eq((B-4n*A)%2n**BigInt(k+7),0n);
}
function neighbors(B,y){if(y===0)return [2,3];if(y===1)return [4];return [(2*y+1)%B,(2*y+2)%B];}
function score(n,b=10,e=3){let s=0;for(;n;n=Math.floor(n/b))s+=(n%b)**e;return s;}
for(let B of [10,100,1000]){
 const b=BigInt(B-1), Q=BigInt(B)**2n,m=b**3n,map=new Uint8Array(B*B);
 for(let s=0n;s<b*b;s++)map[Number(Q*(1n+b*s)/m)]=1;
 for(let a=0;a<B;a++)for(let y=0;y<B;y++)eq(map[a*B+y]===0,neighbors(B,y).includes(a));
}
let c=Uint8Array.from([1]), minima=Array(10).fill(0);
for(let w=1;w<=10;w++){
 const nxt=new Uint8Array(729*w+1);
 for(let s=0;s<c.length;s++)if(c[s])for(let d=0;d<10;d++)nxt[s+d**3]=Math.min(2,nxt[s+d**3]+c[s]);
 for(let d=1;d<=8;d++)if(!minima[d]&&nxt[w*d**3]>=2)minima[d]=w;
 c=nxt;
}
eq(minima.slice(1,9),[8,7,5,6,5,4,7,10]);
function words(w,v) {
 const a=[];function run(i,s,p){if(i===w){if(!s)a.push(p);return;}for(let d=0;d<=9&&d**3<=s;d++)run(i+1,s-d**3,10*p+d);}run(0,v,0);return a;
}
for(const [value,w] of [[1,2],[2,3],[4,5],[24,4],[88,4],[288,3]]){
 ck(words(w,value).length>=2);ck(words(w-1,value).length<2);
}
ck(19n*99999n**5406n>=18n*100000n**5406n);
ck(19n*99999n**5407n<18n*100000n**5407n);
function cycle(n,b,e){const a=[];while(!a.includes(n)){a.push(n);n=score(n,b,e);}const c=a.slice(a.indexOf(n)),i=c.indexOf(Math.min(...c));return c.slice(i).concat(c.slice(0,i));}
const list=[1,2,4,24,88,288];
eq(list.map(n=>cycle(n,10,3).join('.')),['1','371','55.250.133','153','370','153']);
for(const n of list.slice(1)){
 eq(cycle(n,9,3),[128,134,638,1198,470,476,980,540,432,152,856]);
 eq(cycle(n,10,2),[4,16,37,58,89,145,42,20]);
}
for(let n=3;n<=2916;n+=3)eq(cycle(n,10,3),[153]);
for(let w=1;w<=5;w++){
 const B=10**w,par=new Map();
 function root(x){if(!par.has(x))par.set(x,x);let p=par.get(x);if(p===x)return x;p=root(p);par.set(x,p);return p;}
 let n=0;for(let y=2;y<B/2;y++){const a=root(score(y)),b=root(score(y+B/2));if(a!==b){par.set(a,b);n++;}}
 eq(n,[3,39,184,611,1404][w-1]);
}

function profile(A){
 const n=A.length,N=1<<n,H=new Int32Array(N),D=new Int32Array(N*n);H[0]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1){
  let t=s^(1<<i),v=0;if(!t)v=1;else for(let z=t&A[i];z;z&=z-1)v+=D[t*n+31-Math.clz32(z&-z)];
  D[s*n+i]=v;H[s]+=v;
 }
 return [H[N-1],H.reduce((s,x,y)=>s+x*H[(N-1)^y],0)];
}
{
 const G=perms(range(3)).flatMap(p=>range(8).filter(x=>pop(x)%2===0).map(x=>p.flatMap((q,i)=>[2*q+(x>>i&1),2*q+((x>>i&1)^1)])));
 const boards=new Map;for(const A of fixedOrientations(3,0)){
  let best=Infinity;
  for(const g of G){let code=0,b=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)code|=(A[g[i]]>>g[j]&1)<<b++;best=Math.min(best,code);}
  if(!boards.has(best))boards.set(best,A);
 }
 eq(boards.size,12);ck([...boards.values()].every(A=>profile(A)[1]!==288));
 const exceptions=[];
 for(const A of boards.values()){
  const g=G.filter(p=>range(6).every(i=>range(6).every(j=>(A[i]>>j&1)===(A[p[i]]>>p[j]&1))));
  if(g.length!==3)continue;
  let w=[];for(let x=0;x<8;x++){let B=[...A,0];for(let i=0;i<3;i++){let v=2*i+(x>>i&1);B[v]|=64;B[6]|=1<<(v^1);}w.push(profile(B)[0]);}
  exceptions.push([profile(A),w]);
 }
 eq(exceptions[0].flat(),[9,144,99,61,61,31,61,31,31,9]);
 eq(exceptions[1].flat(),[45,432,159,141,141,135,189,159,159,141]);
}

for(let w=1;w<=2;w++){
 const B=10**w,L=9;
 const base=range(B).map(u=>[2*u%B,(2*u+1)%B]);
 const edited=range(B).map(u=>neighbors(B,(u+B-1)%B).map(v=>(v+1)%B));
 eq(edited[1].slice().sort((a,b)=>a-b),[3,4]);eq(edited[2],[5]);
 for(let u=0;u<B;u++)if(u!==1&&u!==2)eq(edited[u].slice().sort((a,b)=>a-b),base[u]);
 const mult=(a,b)=>range(L+1).map(i=>range(i+1).reduce((s,k)=>s+(a[k]??0n)*(b[i-k]??0n),0n));
 function data(out){
  let W=range(B).map(i=>range(B).map(j=>+(i===j))),p=[0n],R=[];
  for(let k=0;k<=L;k++){
   R.push([W[4][1]-W[2][1],W[4][2]-W[2][2],-W[4][1],-W[4][2]]);
   if(k){p[k]=BigInt(range(B).reduce((s,i)=>s+W[i][i],0));}
   W=out.map(row=>range(B).map(i=>row.reduce((s,j)=>s+W[j][i],0)));
  }
  const D=[1n];for(let k=1;k<=L;k++){
   let s=range(k).reduce((s,i)=>s+p[i+1]*D[k-i-1],0n);ck(s%BigInt(k)===0n);D.push(-s/BigInt(k));
  }
  return [D,R,p];
 }
 const [D,R,p]=data(base), [target]=data(edited);
 for(let k=1;k<=L;k++)eq(p[k],2**k-1+gcd(B,2**k-1));
 let canonical=mult([1n,-2n],[1n]);for(let r=1;r<=w;r++){let len=4*5**(r-1),v=[1n];if(len<=L)v[len]=-1n;canonical=mult(canonical,v);}
 eq(D,canonical);
 const a=[1n,...R.map(r=>BigInt(-r[0]))],b=[0n,...R.map(r=>BigInt(-r[1]))],c=[0n,...R.map(r=>BigInt(-r[2]))],d=[1n,...R.map(r=>BigInt(-r[3]))];
 const ad=mult(a,d),bc=mult(b,c);
 eq(target,mult(D,ad.map((x,j)=>x-bc[j])));
}
console.log('Signed Burnside, exact decimal holes, score placement and conditional ranks passed.');
