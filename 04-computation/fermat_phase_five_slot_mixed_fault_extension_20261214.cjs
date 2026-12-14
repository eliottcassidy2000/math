'use strict';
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


function additions(p,o,L,Q,w){
 const S=new Uint8Array(p);for(let x=0;x<p;x++)S[x*x%p]=1;
 const all=Array.from({length:L},(_,i)=>bits(p,o,8+i,S));
 const edges=[];for(let i=0;i<L;i++)for(let j=i+4;j<L;j+=4)if(pop(w[i]^w[j])===3)edges.push([i,j]);
 const banned=new Set(Q),U=[],pre=new Map(),E=(1n<<BigInt(edges.length))-1n;
 const word=k=>{let t=0n;for(let i=0;i<edges.length;i++){
  const [a,b]=edges[i];if(((all[a][k>>5]^all[b][k>>5])>>(k%32))&1)t|=1n<<BigInt(i);
 }return t;};
 function pc(t){let n=0;while(t){t&=t-1n;n++;}return n;}
 for(let k=0;k<p;k++)if(!banned.has(k)){const t=word(k);if(t&&!pre.has(t)){const a=[k,t,pc(t)];pre.set(t,a);U.push(a);}}
 U.sort((a,b)=>b[2]-a[2]);return {U,E,edges,word,pc};
}

const F=additions(2521,1260,1260,A,w1),G=additions(274177,128,64,B,w2);
if(F.edges.length!==122||G.edges.length!==64||F.U.length!==2499||G.U.length!==274166)
 throw Error('wrong pair bank');
let pairs=0;
for(let i=0;i<F.U.length;i++)for(let j=0;j<i;j++)if((F.U[i][1]|F.U[j][1])===F.E)pairs++;
if(pairs!==0||F.U[0][2]!==81||G.U[0][2]!==49)throw Error('bad lower bound');
const ax=[1095,9,90],bx=[63448,214383];
if(ax.some(k=>A.includes(k))||bx.some(k=>B.includes(k)))throw Error('not an extension');
const D1=dist(2521,1260,1260,A.concat(ax));
const D2=dist(274177,128,64,B.concat(bx));
for(const D of [D1,D2])for(let i=0;i<4;i++)for(let j=0;j<4;j++)
 if(D[i][j]!=(i===j?4:2))throw Error('unexpected distance');
console.log({Aconstraints:F.edges.length,Bconstraints:G.edges.length,AcoveringPairs:pairs,BmaxOne:G.U[0][2],ax,bx,D1,D2});
