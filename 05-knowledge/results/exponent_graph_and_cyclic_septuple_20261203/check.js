"use strict";
const A=require("node:assert/strict");

const pop=x=>x.toString(2).replaceAll("0","").length;
function ht(R){
 const n=R.length,M=1<<n,D=new Float64Array(n*M),H=new Float64Array(M);H[0]=1;
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let m=s;m;m&=m-1){
  const i=31-Math.clz32(m&-m),v=D[s*n+i];if(!v)continue;H[s]+=v;
  for(let j=R[i]&~s;j;j&=j-1){const b=j&-j;D[(s|b)*n+31-Math.clz32(b)]+=v;}
 }return H;
}
function cover(R){const H=ht(R),N=H.length-1,W=Array.from({length:R.length+1},()=>Array(N+1).fill(0));W[0][0]=1;
 for(let k=1;k<W.length;k++)for(let m=1;m<=N;m++)for(let s=m;s;s=(s-1)&m)W[k][m]+=H[s]*W[k-1][m^s];
 return W.slice(1).map(v=>v[N]);
}
const circ=D=>Array.from({length:7},(_,i)=>D.reduce((s,d)=>s|(1<<((i+d)%7)),0));
const cyclic=circ([1,2,3]),paley=circ([1,2,4]);

function wrap(R,a){
 const n=R.length,N=n+a+1,T=Array(N).fill(0),j=N-1;
 for(let i=0;i<n;i++)T[i]=R[i]|(((1<<a)-1)<<n);
 for(let i=n;i<j;i++)for(let k=i+1;k<=j;k++)T[i]|=1<<k;
 T[j]=(1<<n)-1;return T;
}
function fill(n,b){
 const R=Array(n).fill(0);let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if((b>>k++ )&1)R[i]|=1<<j;else R[j]|=1<<i;}
 return R;
}
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}

function make(n,m){
 const r=Array.from({length:n},(_,i)=>i+1<n?1<<(i+1):0);
 let k=0;
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){if(m>>k++&1)r[i]|=1<<j;else r[j]|=1<<i;}
 return r;
}
function bc(R,v){
 const n=R.length,all=((1<<n)-1)^(1<<v), W=Array(8).fill(0);
 function dp(left,past,j){
  if(!left)W[j]++;
  if(left&&j<7&&past!==v&&(past===-1||R[past]>>v&1))dp(left,v,j+1);
  if(!left&&past!==v&&(past===-1||R[past]>>v&1)&&j<7)W[j+1]++;
  for(let x=past===-1?left:left&R[past];x;x&=x-1){
    const b=x&-x;dp(left^b,31-Math.clz32(b),j);
  }
 }
 dp(all,-1,0);return W;
}

const C=cover(cyclic),P=cover(paley);
A.deepEqual(C,[175,1638,6678,15120,20160,15120,5040]);
A.deepEqual(P,[189,1638,6678,15120,20160,15120,5040]);
A.deepEqual([ht(wrap(cyclic,2)).at(-1),ht(wrap(paley,2)).at(-1)],[5789,5859]);
function blow(R,v,U){
 const n=R.length,groups=R.map((_,i)=>i===v?Array.from({length:U.length},(_,j)=>j):[U.length+(i<v?i:i-1)]);
 const S=Array(n+U.length-1).fill(0);
 for(let i=0;i<U.length;i++)S[i]=U[i];
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(R[i]>>j&1)for(const a of groups[i])for(const b of groups[j])S[a]|=1<<b;
 return S;
}
const Q=[2,4,9,3];A.deepEqual(bc(Q,0),[3,5,2,0,0,0,0,0]);A.deepEqual(bc(Q,1),[1,5,3,0,0,0,0,0]);
A.deepEqual([ht(blow(Q,0,cyclic)).at(-1),ht(blow(Q,1,cyclic)).at(-1),ht(blow(Q,0,paley)).at(-1),ht(blow(Q,1,paley)).at(-1)],[4151,5789,4221,5859]);
A.equal(ht([184,133,233,146,38,74,27,112]).at(-1),593);
A.equal(ht([220,361,18,20,34,77,284,382,61]).at(-1),827);
A.ok(prime(593)&&prime(827)&&prime(265007));
const small=new Set;
for(let n=1;n<=5;n++)for(let t=0;t<2**Math.max(0,(n-1)*(n-2)/2);t++){
 const R=make(n,t);for(let v=0;v<n;v++){
 const b=bc(R,v),p=C.reduce((s,x,i)=>s+x/7*b[i+1],0);if(p<593)small.add(p);
 }}
A.deepEqual([...small].sort((a,b)=>a-b),[25,75,125,309]);
const h25=new Set,h5=new Set;
for(let n=1;n<=7;n++)for(let m=0;m<2**Math.max(0,(n-1)*(n-2)/2);m++){
 const R=make(n,m),H=ht(R),N=H.length-1;if((H[N]!==25)&&(H[N]!==5||n===7))continue;
 let w=0;for(let a=1;a<N;a++)w+=H[a]*H[N^a];
 (H[N]===25?h25:h5).add(w+2*H[N]);
}
A.deepEqual([...h25].sort((a,b)=>a-b),[304,548,608]);
A.deepEqual([...h5].sort((a,b)=>a-b),[32,64,128]);
function lm(n){return ((n%7)*([0,1,-1,-1,1][n%5])+7)%7;}
A.deepEqual([2,3,4,8,9,13].map(lm),[5,4,4,6,2,1]);
const bin=(n,k)=>{let v=1;for(let j=1;j<=k;j++)v=v*(n+1-j)/j;return v;};
const euler=r=>[bin(r+5,5),r%7===0?1:r%7===1?-1:0,r%2===0?bin(r/2+2,2):0,r%3===0?r/3+1:0,r%6===0?1:0];
A.deepEqual(euler(6),[462,0,10,3,1]);
for(let i=1;i<6;i++)A.ok(new Set(euler(i)).size<5);
console.log({small:[...small].sort((a,b)=>a-b),leastPrimeModule:593,another:827,euler6:euler(6),covers:[C,P]});
