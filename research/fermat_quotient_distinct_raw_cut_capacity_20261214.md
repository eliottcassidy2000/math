# Distinct Fermat slots have a stricter cut bound than arbitrary quotient questions

Keep the original ten 274177 slots and the two extra slots 133547 and 135026, and recover the 16-class quotient of the 64 local phases against s arbitrary wrong answers. Queries here are **distinct raw slots at 274177 only**. A small-prime query may help distinguish different mod-four residues in the full CRT problem; the cross-quotient certificate below does not charge it.

The [nested cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) gives the arbitrary-question slope 15/4 and retains stronger bounds for some low error budgets. Counting the actual physical columns gives new lower bounds of **378 additional slots at s=100** (versus 368 from that staircase), **1,934 at s=500**, and **3,884 at s=1,000**. These are necessary bounds, not constructions. The 16-class quotient is indexed by consecutive groups of four local phase rows, with the archive's phase origin n=8.

## Keep all four phase rows per quotient label

For a slot of total Hamming weight u, let w_i count its ones in class i, i=0,…,15. The slot separates exactly
```
u(64−u) − Σ_i w_i(4−w_i)
```
cross-class pairs. There are 1,920 such pairs. The second term charges separations that were spent **inside** classes, where the quotient decoder doesn't need them. Equivalently, its separation count between classes i and j is 4(w_i+w_j)−2w_iw_j. Unique decoding requires every cross-class pair to differ in at least 2s+1 positions. The retained columns contribute a total of 11,572 separations. Among all unused physical slots the exact cap is **994**, with 96 slots attaining it. The next levels 992, 990, 988 and 986 have 128, 288, 768 and 1,200 slots respectively. Thus a lower bound is to take the least m such that the m largest unused cut scores sum to at least 1920(2s+1)−11572. It is a packing relaxation: each column is counted at most once but the required separation of each named pair isn't separately enforced.

A cyclic class-distance weighting gives an independent certificate. Give a pair between classes of circular distance t=1,…,8 the integer weight (11,12,12,13,12,12,13,12)_t. There are 23,296 units of pair weight, the retained bank supplies 140,380 cut-weight units, and no unused column supplies more than 12,034. This sharpens the single-cap line to m≥ceil((23296(2s+1)−140380)/12034), whose coefficient on s is about **3.8717**, above both 15/4 for arbitrary queries and 3840/994 for the unweighted physical cap. Its distinct-slot histogram gives 88 at s=25; the unweighted histogram can be stronger at larger s. These are statements about a finite supply of distinct physical slots, not asymptotics in an unbounded search space. No primality claim is made.

## Exact replay

```js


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

const p=274177, o=128, square=new Uint8Array(p);
for(let y=0;y<p;y++)square[y*y%p]=1;
const M=Array.from({length:64},(_,i)=>bits(p,o,i+8,square));
const named=B.concat([133547,135026]), used=new Set(named);
function cap(k){
 let cross=0,within=0,u=0,err=0;
 const h=k&31,j=k>>5;
 for(let i=0;i<64;i+=4){
  const w=(M[i][j]>>>h&1)+(M[i+1][j]>>>h&1)+(M[i+2][j]>>>h&1)+(M[i+3][j]>>>h&1);
  u+=w;within+=w*(4-w);err+=Math.min(w,4-w);
 }
 cross=u*(64-u)-within;
 return {cross,within,u,err};
}
const hist=new Uint32Array(1025),full=new Uint32Array(1025),cert=[];
let max=-1,initial=0,minErr=99,initFull=0;
for(let k=0;k<p;k++){
 const {cross,u,err}=cap(k);
 if(k)minErr=Math.min(err,minErr);
 if(used.has(k)){initial+=cross;initFull+=u*(64-u);continue;}
 hist[cross]++;full[u*(64-u)]++;
 if(cross>max){max=cross;cert.length=0;}
 if(cross===max)cert.push(k);
}
function lb(s,counts,R,D){
 let need=R*(2*s+1)-D,read=0;
 for(let k=counts.length-1;k>0&&need>0;k--){
  let a=Math.min(counts[k],Math.ceil(need/k));need-=a*k;read+=a;
 }
 return need>0?null:read;
}
const table=[1,2,9,12,20,100,500,1000].map(s=>[s,lb(s,hist,1920,initial),lb(s,full,2016,initFull)]);

const coeff=[11,12,12,13,12,12,13,12], CW=new Uint32Array(12500), U=new Uint8Array(16);
let Dw=0,maxW=-1,atW=-1;
for(let k=0;k<p;k++){
 const h=k&31,j=k>>5;
 for(let i=0;i<16;i++)U[i]=(M[4*i][j]>>>h&1)+(M[4*i+1][j]>>>h&1)+(M[4*i+2][j]>>>h&1)+(M[4*i+3][j]>>>h&1);
 let weight=0;for(let t=1;t<=8;t++)
  for(let i=0;i<(t===8?8:16);i++){
   const a=U[i],b=U[(i+t)%16];weight+=coeff[t-1]*(4*(a+b)-2*a*b);
  }
 if(used.has(k))Dw+=weight;
 else {CW[weight]++;if(weight>maxW){maxW=weight;atW=k;}}
}
const weighted=[1,2,9,12,20,25,50,100,500,1000].map(s=>[s,lb(s,hist,1920,initial),lb(s,CW,23296,Dw)]);

if(max!==994||cert.length!==96||initial!==11572||minErr!==10)throw Error("physical cap");
if([992,990,988,986].map(i=>hist[i]).join()!=="128,288,768,1200")throw Error("cut counts");
if(Dw!==140380||maxW!==12034||atW!==20243||CW[maxW]!==32)throw Error("weighted cap");
if(table[5][1]!==378||table[6][1]!==1934||table[7][1]!==3884||weighted[5][2]!==88)throw Error("limits");
console.log({max,initial,Dw,maxW,table,weighted});
```
