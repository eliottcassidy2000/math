'use strict';
const A=require('node:assert/strict');
function hp(a){let n=a.length,N=1<<n,d=new Float64Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(N-1)*n+j];return h;}
function add(A,x){return [...A.map((z,i)=>z|((x>>i&1)?0:1<<A.length)),x];}
function six(){const es=[];for(let i=0;i<6;i++)for(let j=i+2;j<6;j++)es.push([i,j]);let data=[];
 for(let m=0;m<1024;m++){let A=[2,4,8,16,32,0];for(let k=0;k<es.length;k++){let [i,j]=es[k];if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 if(hp(A)!==23)continue;let a=[];for(let x=0;x<64;x++)a.push(hp(add(A,x)));data.push({m,A,a});}return data;}
function flip(A,i,j){let T=[...A];T[i]^=1<<j;T[j]^=1<<i;return T;}function nbr(A){let z=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){let B=flip(A,i,j);z.push({e:[i,j],B,h:hp(B)});}return z;}
function del(A,k){let S=Array.from({length:A.length},(_,i)=>i).filter(i=>i!==k);return S.map(i=>S.reduce((x,j,p)=>x|((A[i]>>j&1)<<p),0))}
const R=n=>Array.from({length:n},(_,i)=>i);
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
function framed(n,m){
 let A=R(n).map(i=>i+1<n?1<<(i+1):0),k=0;
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++,k++){if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 return A;
}
for(let n=1;n<6;n++)for(let m=0;m<1<<((n-1)*(n-2)/2);m++)A(hp(framed(n,m))!==23);
const D=six(),P=perm(R(6));
function can(A){return Math.min(...P.map(p=>{let z=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)z=z*2+(A[p[i]]>>p[j]&1);return z;}));}
function converse(A){return R(A.length).map(i=>R(A.length).reduce((x,j)=>x|((A[j]>>i&1)<<j),0));}
let C=new Map();for(let b of D)C.set(can(b.A),b.A);
A.equal(D.length,92);A.deepEqual([...C.keys()].sort((a,b)=>a-b),[1041,1088,1096,1155]);
for(let [u,v] of [[1041,1155],[1088,1096]])A.equal(can(converse(C.get(u))),v);
let cnt=0;for(let x of D)for(let h of x.a){A(h!==125&&h!==127);cnt++;}
A.equal(cnt,5888);
let S=[14,60,56,48,33,1],T=[26,52,57,50,32,1];
const m=[30,26,27,19,3],h=[105,109,109,121,123];
for(let j=0;j<m.length;j++){A.equal(hp(add(S,m[j])),h[j]);
 if(j){let b=m[j]^m[j-1];A.equal(b&(b-1),0);}}
function packLedger(A,u=-1,v=-1){
 const n=A.length,cs=[], all=(1<<n)-1;
 for(let i=0;i<n;i++){
  function f(j,k,M){
   if(k>=3&&k%2&&(A[j]>>i&1))cs.push({M,k});
   for(let x=i+1;x<n;x++)if(!(M>>x&1)&&(A[j]>>x&1))f(x,k+1,M|1<<x);
  }f(i,1,1<<i);
 }
 function hpSubset(M){if(!M)return 1;let s=R(n).filter(i=>M>>i&1);
 return hp(s.map(i=>s.reduce((m,j,k)=>m|(A[i]>>j&1)<<k,0)));}
 if(v===-1){
  let z=[0,0,0];for(let {M,k} of cs)if(M>>u&1)z[(k-3)/2]+=hpSubset(all^M);
  return z;
 }
 let z=0;for(let a of cs)if(a.M>>u&1){
  if(a.M>>v&1)z+=2*hpSubset(all^a.M);
  else for(let b of cs)if((b.M>>v&1)&&!(a.M&b.M))z+=4*hpSubset(all^a.M^b.M);
 }return z;
}
A.deepEqual(m.map(b=>packLedger(add(S,b),6)),[[17,16,8],[17,18,8],[17,18,8],[18,22,9],[22,18,10]]);
A.equal(hp(add(S,27))-hp(add(S,26))-hp(add(S,31))+hp(add(S,30)),8);
A(!R(6).some(i=>hp(add(S,26^1<<i))===121));A.equal(hp(add(S,27^8)),121);
let n125=0;for(let m=0;m<32768;m++){
 let B=framed(7,m);if(hp(B)!==125)continue;n125++;
 A(!nbr(B).some(x=>x.h===123||x.h===127));
}A.equal(n125,125);
function make(U,a,b){return add(add(U,a),b);}
for(let [U,b,c,e,F] of [[T,50,119,4,[[123,59,49,38],[125,65,49,34]]],[S,44,125,1,[[125,77,37,34],[127,75,37,38]]]]){
 for(let [B,f] of [[make(U,b,c),F[0]],[make(U,b^e,c),F[1]]]){
  let x=hp(B),y=hp(del(B,7)),z=hp(del(B,6)),k=x-y-z+23;
  A.deepEqual([x,y,z,k],f);A.equal(packLedger(B,6,7),k);
 }}
let U=make(S,44,125),V=flip(U,3,5),W=flip(U,0,6);
A.deepEqual([V,U,W,flip(V,0,6)].map(hp),[123,125,127,133]);A.equal(hp(del(del(V,7),6)),25);
for(let [id,T] of C){
 let H=new Map();for(let a=0;a<64;a++)for(let b=0;b<128;b++){
  let x=hp(make(T,a,b));if([123,125,127].includes(x))H.set(a*128+b,x);
 }
 let hits=[0,0];for(let [m,h] of H)for(let j=0;j<13;j++)if(H.get(m^1<<j)===h+2)hits[(h-123)/2]++;
 A.deepEqual(hits,[1041,1155].includes(id)?[4,0]:[0,2]);console.log('core',id,'midpoint 124 and 126 edges:',...hits);
}
console.log('92 framed height-23 cores, 5888 one-apex assignments, and all order-seven lower bounds verified.');
