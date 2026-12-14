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

function experimental(H,wide=8){
 let nodes=0, failed=new Set(),deepest=0,successCalls=0,maxOptions=0;
 function go(Z,O,M,r){
  nodes++;if(Z.length+O.length<=1){if(Z.length+O.length===1)deepest=Math.max(deepest,H-r);return Z.length?Z[0]:O.length?O[0]:null;}
  if(!r||!M||Z.length*(r+1)+O.length>2**r)return undefined;
  let key;
  if(r<=8){key=r+":"+M+":"+Z.join(",")+":"+O.join(",");if(failed.has(key))return undefined;}
  const Q=[],a0=Z.length,a1=O.length,cap=2**(r-1);
  for(let m=M;m;m&=m-1){
    const b=m&-m,c=31-Math.clz32(b);let z=0,o=0;
    for(const x of Z)z+=+(!!(x&b)); for(const x of O)o+=+(!!(x&b));
    const lo=r*(a0-z)+z+a1-o,hi=r*z+a0-z+o;
    const v=Math.max(lo,hi);
    if(v<=cap)Q.push([c,v,lo,hi]);
  }
  Q.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);
  maxOptions=Math.max(maxOptions,Q.length);
  for(const [c,x,lo,hi] of Q.slice(0,r>13?1:r>8?wide:31)){
    const b=1<<c,Z0=[],Z1=[],O0=[],O1=[];
    for(const x of Z)if(x&b){Z1.push(x);O0.push(x);}else{Z0.push(x);O1.push(x);}
    for(const x of O)(x&b?O1:O0).push(x);
    const T=M^b;
    let L,R;
    if(lo>=hi){L=go(Z0,O0,T,r-1);if(L===undefined)continue;R=go(Z1,O1,T,r-1);if(R===undefined)continue;}
    else {R=go(Z1,O1,T,r-1);if(R===undefined)continue;L=go(Z0,O0,T,r-1);if(L===undefined)continue;}
    successCalls++;return [c,L,R];
  }
  if(key)failed.add(key);
  return undefined;
 }
 const tree=go(W,[],0x7fffffff,H);
 if(tree===undefined)throw Error("no strategy found");
 let tests=0,limit=0;
 // Independent truth simulation of the successful policy, not of the abandoned branches.
 for(const x of W)for(let bad=-1;bad<H;bad++){
   let t=tree,d=0,seen=0;
   while(Array.isArray(t)){
     const b=1<<t[0];if((seen&b)||d>=H)throw Error("invalid query path");seen|=b;
     let bit=+(!!(x&b))^(d===bad?1:0);t=t[1+bit];d++;
   }
   if(t!==x)throw Error("wrong decode");limit=Math.max(limit,d);tests++;
 }
 return {nodes,failed:failed.size,successfulSearchCalls:successCalls,root:tree[0],tests,maximum:limit};
}

const result=experimental(20);
if(result.tests!==423360 || result.maximum!==20)throw Error(JSON.stringify(result));
console.log(result);
