'use strict';
const replay=()=>{
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

function dist(p,o,L,Q){
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const word=[];
 for(let t=0;t<L;t++){
  const [a,C]=board(p,o,8+t),F=(a*a+1)%p;
  word.push(Q.reduce((w,k,i)=>{const z=(a+1+C*k)%p;return w|(sq[((z*z%p-F)+p)%p]<<i);},0));
 }
 const D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  const x=i%4,y=j%4;D[x][y]=D[y][x]=Math.min(D[x][y],pop(word[i]^word[j]));
 }
 return D;
}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

const memo=new Map(),stats={calls:0,leaf:0,fail:0,cache:0,nonfirst:0};
function build(X,M,r,e){
 stats.calls++;
 if(X.length<=1){stats.leaf++;return X.length?X[0]:null;}
 if(r<=e||pop(M)<e+1||X.length>2**(r-e))return undefined;
 const key=X.length<=18?M+'/'+r+'/'+e+'/'+X.join():null;
 if(key!==null&&memo.has(key)){stats.cache++;return memo.get(key);}
 const cap=2**(r-e-1),Q=[];
 for(let m=M;m;m&=m-1){
  const b=m&-m,k=31-Math.clz32(b);let n=0;
  for(const x of X)n+=+(!!(x&b));
  const max=Math.max(n,X.length-n);
  if(n&&n<X.length&&max<=cap)Q.push([max,k]);
 }
 Q.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 let solution;
 for(let i=0;i<Q.length;i++){
  if(r-e>9&&i>=8)break;
  const k=Q[i][1],b=1<<k,L=[],R=[];
  for(const x of X)(x&b?R:L).push(x);
  const l=build(L,M^b,r-1,e);if(l===undefined)continue;
  const q=build(R,M^b,r-1,e);if(q===undefined)continue;
  const t=e?build(X,M^b,r-1,e-1):null;if(t===undefined)continue;
  solution=[k,l,q,t];stats.nonfirst+=+(i>0);break;
 }
 if(solution===undefined)stats.fail++;
 if(key!==null&&memo.size<300000)memo.set(key,solution);
 return solution;
}
const root=build(W,0x7fffffff,16,1);

if(!root)throw Error('no tree');let total=0,longest=0;for(const x of W)for(let e=-1;e<16;e++){
 let t=root,k=0,M=0;
 while(Array.isArray(t)){const bit=1<<t[0];if(M&bit||k>=16)throw Error('repeat'); M|=bit;t=k++===e?t[3]:t[1+ +(!!(x&bit))];}
 if(t!==x)throw Error('decode');longest=Math.max(longest,k);total++;
}
return {total,longest};

};
const z=replay();if(z.total!==342720||z.longest!==16)throw Error(JSON.stringify(z));console.log(z);
