# The first live depth-64 square chord has no square rival through 24

Extend the [step-five chord classification and length-20 audit](collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md), retaining the full benchmark, not just phases new against the root bank. All contracting fresh incoming words through length 24 fail the same prime-square tests with the same chord root q (odd and ±18 mod 113). The exact last five contracting-tape counts, for lengths 20 through 24, are 16,664; 21,700; 82,160; 110,056; 390,656. The 390,656 length-24 instances are all excluded.

The equal-slope case remains length 5 with four odd steps, and the original unfavorable offset check still applies. The expanding-slope bound in the earlier note increases to 32·3^24 = 9,037,745,495,392, still below the least depth-64 representative 27,584,393,904,123. In fact the weaker upper bound 10^13 is sufficient here. Thus no expanding word has to be added at this horizon. This is an exclusion at the marked fifth landing only.

The replay caches only a local square image, indexed by p and the reduced coefficient A. It must not cache the verdict when B or C changes. Reducing the coefficients before multiplying the square residues keeps the JavaScript computations exact. At 113, enumerate *all* square classes from roots lifting ±18, not only their least representatives.

```js
const ps=[2,3,5,7,11,13,17,19,23,31,37,43,61,73,97,113];
const tables=ps.map(p=>{const m=p*p;return [p,m,[...new Set(Array.from({length:m},(_,i)=>i*i%m))]]});
const cache=new Map();
const Q113=[...new Set(Array.from({length:113*113},(_,i)=>i).filter(i=>i%113===18||i%113===95).map(i=>i*i%(113*113)))];
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);const counts=[];
for(let k=1;k<=24;k++){let tested=0;
 for(let w=0;w<2**(k-1);w++){
  let D=0,s=0;for(let i=0;i<k;i++)if((w>>>i)&1){s++;D=3*D+2**i;}
  if(2**k*81>=32*3**s)continue;
  tested++;
  let A=2**k*81,B=113*3**s,C=113*D-85*2**k;
  const g=gcd(A,gcd(B,C));A/=g;B/=g;C/=g;
  const pass=tables.every(([p,m,T])=>{
   const a=A%m,b=B%m,c=(C%m+m)%m,key=p+':'+a;
   let S=cache.get(key);
   if(!S){S=new Uint8Array(m);for(const x of (p===113?Q113:p===2?[1]:T))S[a*x%m]=1;cache.set(key,S);}
   return T.some(x=>S[(b*x+c)%m]);
  });
  if(pass)throw Error(JSON.stringify([k,w,A,B,C]));
 }
 counts.push(tested);
}
if(String(counts.slice(19))!=='16664,21700,82160,110056,390656')throw Error(counts);

```
