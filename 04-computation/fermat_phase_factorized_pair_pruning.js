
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


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


function local(W,used,ans){
 const groups=Array.from({length:8},()=>[]);
 for(let i=0;i<W.length;i++){
  const c=pop((W[i]^ans)&used);
  if(c<=1)groups[(i%4)*2+c].push(i);
 }return groups;
}
function ledger(A,B){let z=0,o=0;for(let r=0;r<4;r++){
 const a=2*r;
 z+=A[a].length*B[a].length;
 o+=A[a+1].length*B[a].length+A[a].length*B[a+1].length;
}return [z,o];}
function minima(W,groups,mask){
 return groups.map((G,i)=>groups.map((H,j)=>{
   let d=Infinity,e=Infinity;
   for(const a of G)for(const b of H){
    const v=pop((W[a]^W[b])&mask);
    d=Math.min(d,v);if(a!==b)e=Math.min(e,v);
   }return [d,e];
 }));
}
const J=Array.from({length:4},(_,r)=>[[2*r,2*r,0],[2*r+1,2*r,1],[2*r,2*r+1,1]]).flat();
function factorReject(A,B,leftA,leftB){
 const D=minima(w1,A,leftA),E=minima(w2,B,leftB);
 for(const [a,b,c] of J)for(const [x,y,z] of J){
  const [da,ea]=D[a][x],[db,eb]=E[b][y];
  if(Math.min(ea+db,da+eb)<3-c-z)return true;
 }return false;
}
let seed=173781;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
for(let t=0;t<100;t++){
 const truth=W[rand(W.length)],k=9+rand(12),Q=[];
 for(let i=0;i<31;i++)Q.push(i);
 for(let i=0;i<k;i++){const j=i+rand(31-i);[Q[i],Q[j]]=[Q[j],Q[i]];}
 let used=0,ans=0;
 for(const bit of Q.slice(0,k)){used|=1<<bit;ans|=truth&(1<<bit);}
 if(t%3===0)ans^=1<<Q[rand(k)];
 else if(t%3===1){ans^=1<<Q[0];ans^=1<<Q[1];}
 const A=local(w1,used&((1<<21)-1),ans&((1<<21)-1));
 const B=local(w2,used>>>21,ans>>>21);
 const G=[[],[]],left=0x7fffffff^used;
 for(const w of W){const c=pop((w^ans)&used);if(c<=1)G[c].push(w);}
 if(ledger(A,B).join()!==G.map(x=>x.length).join())throw Error("count");
 let bad=false;for(let a=0;a<2;a++)for(let b=a;b<2;b++)for(const x of G[a])for(const y of G[b])
   if(x!==y&&pop((x^y)&left)<3-a-b)bad=true;
 if(factorReject(A,B,left&((1<<21)-1),left>>>21)!==bad)throw Error("distance");
}
