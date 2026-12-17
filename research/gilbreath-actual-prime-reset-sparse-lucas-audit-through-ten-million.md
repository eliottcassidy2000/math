# An exact sparse Lucas audit of both reset conditions through 9,999,991

On the genuine consecutive-prime tape anchored at 2, both the whole-terminal reset condition and the next-prime cap hold at every append through **9,999,991**, depth **664,578**. This extends [the direct short-collar scan](https://github.com/eliottcassidy2000/math/blob/85ced30a1e361b5927bc18aa76ae541a4c446c71/research/gilbreath-terminal-reset-short-suffix-audit-through-two-million.md) with an exact sparse algorithm. It differs from [packed prefix-XOR tails](https://github.com/eliottcassidy2000/math/blob/8dbcd193f68d1d90267ef5d81b87a40ed8351147/research/gilbreath-actual-prime-reset-packed-pascal-tail.md): instead of updating the cold tail even one word at a time, do not materialize it at all.

Use zero-based p_n and let C(n,i) be the rightmost full difference at depth i after appending p_n. The even interior of the right edge, 1≤i≤n−1, is stored in half-height units, and its cold values are 0 and 1. Maintain a prefix ending at the last value greater than 1. A missing tail value is **certified** cold, and so equals its parity. If B_j=(p_j−p_(j−1))/2 mod 2 for j≥2, that parity is
```
C(n,i)/2 ≡ XOR_{s submask of i−1} B_(n−s) .
```
This is the Lucas parity of a half-gap triangle ending at the current prime, not an assertion that the triangle is cold by parity alone.

## Inductive exactness of the sparse update

Appending p_n starts the even right edge at x=(p_n−p_(n−1))/2. Each successive interior value is x←|x−C(n−1,i)/2|. Walk the stored prefix. Continue past it only while x>1, recovering the old (certifiably cold) drivers by the parity formula when needed. As soon as x≤1 and no stored hot driver remains, every remaining step maps two values in {0,1} to {0,1}. This certifies the **entire** omitted tail of the new edge. The next wall value must then be 1 because the last old driver is 1 in full units and the last even value is 0 or 2. If the scan reaches the last even slot while x>1, return that failure, rather than silently stopping. This induction proves the method independent of any measured bound on the hot prefix length.

## Fast checks on the whole reset interval

Before appending, scan the old edge in reverse half-height order with radius R=1 (full radius 2). Each preceding even driver a must satisfy a≤R, then R←R+a. Stop once R is at least the largest half-gap so far: absolute differences of nonnegative half-gaps cannot exceed their input maximum. This is the [bounded-entrance collar](https://github.com/eliottcassidy2000/math/blob/42ae25e2e5677d06d175d7a3a02e8278ae860e5a/research/gilbreath-terminal-bounded-entrance-shortest-collar.md). Stored hot prefix values are read exactly when needed. For long cold edges, pack the first 256 columns of all parity rows into 256-bit row vectors (V_t), with
```
V_t[j] = XOR_{s submask of t} B_(s+j+2).
```
This is the subset-zeta transform of shifted input bit vectors. The nearest cold drivers to the wall at an append of p_n come from row-depth t=n−3−j, column j of this parity chart. Query those entries, falling back to direct submask parity if the collar ever needs more columns. The transform batches parity calculations; it is not used to certify temperature. Finally, the verified apex 1 implies the next-prime cap without summing the full edge: (|x-c|≥x-c) at each fold gives (1≥p_n-sum_i C(n-1,i)).

## Results and replay

A direct scalar edge replay agrees on the first 4,096 appends (8,386,560 even entries checked, comparing every stored value and the omitted-tail cap; every omitted parity through append 257 was also checked directly). The longest stored prefix ended at entry 134, at p_n=7,623,457. The longest backward collar was 225 drivers at p_n=4,653,277. Just 12,313,764 scalar updates of interior cells were needed, rather than materializing about 2.2×10^11 even entries. These are finite measurements, not uniform upper bounds.

The three underlying distinctions also appear in [curried Pascal finite horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md), [marked two-case folds](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-DYADIC-WALL.md), and [the measured hot carry in a packed tail](https://github.com/eliottcassidy2000/math/blob/8dbcd193f68d1d90267ef5d81b87a40ed8351147/research/gilbreath-actual-prime-reset-packed-pascal-tail.md). Promising all-height questions remain: why the backward radius always clears the driver's bound on genuine primes, and why the omitted tail becomes cold before the next actual wall. No proof of Gilbreath follows from this finite census.

```js
const run=()=>{
function scan(N,audit){
const C=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!C[p])for(let q=p*p;q<=N;q+=p)C[q]=1;
const P=[];for(let p=2;p<=N;p++)if(!C[p])P.push(p);
const B=new Uint8Array(P.length);for(let j=2;j<P.length;j++)B[j]=((P[j]-P[j-1])/2)&1;
const M=2**Math.ceil(Math.log2(P.length)),W=8,Z=new Uint32Array(M*W);
for(let w=0;w<W;w++){let word=0;for(let t=M-1;t>=0;t--){word=(word<<1)|(B[t+2+32*w]??0);Z[t*W+w]=word;}}
for(let u=1;u<M;u*=2)for(let b=0;b<M;b+=2*u){let j=(b+u)*W,k=b*W,end=j+u*W;for(;j<end;j++,k++)Z[j]^=Z[k];}
let R=[],T=[],last=0,scalar=0,pop=0,maxLast=[0,0,0],maxRead=[0,0,0],checks=0,gmax=1,maxCollar=[0,0,0],collarReads=0,fastChecks=0;
function cold(n,i){let m=i-1,s=m,x=0;do{x^=B[n-s];pop++;if(s===0)break;s=(s-1)&m;}while(true);return x;}
let direct=[3,1];
for(let n=2;n<P.length;n++){
 let rad=1,l=0;
 for(let i=n-2; i>=1&&rad<gmax; i--,l++){const t=i-1;const a=i<=last?R[i]:l<32*W?((Z[t*W+(l>>5)]>>>(l&31))&1):cold(n-1,i);if(a>rad)throw ['collar fail',n,i,a,rad];if(i>last&&l<32*W&&(n<=257||n%50000===0)){if(a!==cold(n-1,i))throw ['zeta check',n,i];fastChecks++;}rad+=a;collarReads++;}
 if(l>maxCollar[0])maxCollar=[l,n,P[n]];
 let x=(P[n]-P[n-1])/2;gmax=Math.max(gmax,x);T[1]=x;let next=x>1?1:0,j=1;
 for(;j<=n-2&&(j<=last||x>1);j++){const v=j<=last?R[j]:cold(n-1,j);x=Math.abs(x-v);T[j+1]=x;if(x>1)next=j+1;scalar++;}
 if(x>1)throw [n,P[n],2*x-1];
 if(next>maxLast[0])maxLast=[next,n,P[n]];
 if(j-1>maxRead[0])maxRead=[j-1,n,P[n]];
 if(n<=audit){
   let q=P[n],E=[q];for(const c of direct)E.push(q=Math.abs(q-c));direct=E;
   if(q!==1)throw ["direct wall",n];
   for(let k=1;k<n;k++){const y=k<=next?T[k]:n<=257?cold(n,k):E[k]/2;if(2*y!==E[k]||k>next&&y>1)throw ["direct edge",n,k,y,E[k]];checks++;}
 }
 [R,T]=[T,R];last=next;
}
return {N,n:P.length-1,p:P.at(-1),maxLast,maxRead,scalar,pop,checks,maxCollar,collarReads,fastChecks};
}
return scan;
};
const r=run()(10000000,4096);
if(String([r.n,r.p,...r.maxLast,...r.maxCollar,r.scalar,r.checks])!==
   "664578,9999991,134,516042,7623457,225,325903,4653277,12313764,8386560")throw "census";
console.log(r);
```
