# Ratio 32 closes: the unique universal fixed bank has 24 lags

2026-12-11. Extends the [fixed-bank theorem](shannon_rule30_fixed_lag_bank_dyadic_period_ratio_20261211.md), Euler's ratio-16 result and sparse ratio-32 test, and [Gauss's first-frequency sieve](gauss_fixed_lag_bank_first_frequency_weight_divisibility_20261211.md). At dyadic period ratio 32 the optimum is **24**, exactly the odd plus four-divisible lags after folding. This is a complete exact binary-word computation through the remaining critical weights, not a proof for larger ratios.

By Shannon's reduction take the longer clock to have length 64. Its parity rows E,O each have length 32. We exclude an invisible primitive word to the proposed bank by three checks:

    common weight w   first active order q   candidate row pairs    survivors
          8                     8                       0                 0
         16                     8                24084480                 0
         16                    16                   65536                 0

The “candidate” column is after a cyclotomic folded test, equality of the eight marked ordinary autocorrelations, and excluding simultaneous half-periodicity; the last column also imposes every odd-lag relation. Complementation covers weight 24. Gauss's q|w and q≥8 leave no other weights or orders, since the all-constant row case is jointly half-periodic.

## Why the finite certificate is exhaustive

At first active order q both rows have the same count C=w/(q/2) in each residue class modulo q/2, with C even. Write d_r=n_r−C/2 where n_r is the count in residue r modulo q; the opposite class has count C−n_r. Evaluation at a primitive qth root is exactly 2 Σ_(r<q/2)d_r ζ^r. Test these folded polynomials in the exact ring Z[X]/(X^(q/2)+1). The necessary identities are E·conj(O)=X·conj(E)·O, and the even norm identity |E(X)|²+|E(−X)|²=|O(X)|²+|O(−X)|². Discard zero folded polynomials: if one is zero so is the other at that order by the norm identity, contradicting first activity. For each surviving ordered folded pair enumerate **all** binary lifts realizing their residue counts. Fix E to be circular-minimum by simultaneous rotation; O still ranges over all lifts. There is no loss because simultaneous rotation preserves the two exact constraints. Bucket O by its even autocorrelation vector, then compare the remaining odd-lag symmetry C_EO(s)=C_EO(−s−1). Nothing here replaces the binary lifts by unconstrained integer counts.

The known 3m/4 bound proves minimality. For uniqueness, equality there requires all odd lags and one entire even class. The class 2 mod 4 fails not just at ratio 16 but at every dyadic ratio m≥8. Use the reflection-symmetric 2m-word with ones in the length-four block [m/2−2,m/2+1] and its negative. Its two parity rows each are two neighboring pairs. The distances between starts of the pairs are m/2−1 in E and m/2 in O. Thus the difference of their autocorrelation polynomials is

    X^(m/2)(2+X+X^(-1))(X+X^(-1)−2)
      = X^(m/2)(X²+X^(-2)−2).

It has only even row lags, so all original lags 2 mod 4 are silent. Odd original lags are silent by reflection (exchange t and −t−lag); parity is balanced. The word is primitive since the E row is not fixed by its half-turn (its two pair starts have distance m/2−1). This rules out that second candidate uniformly. The exact ratio-32 result is therefore unique up to lag sign and the stipulated q/2 scaling.

## Exact replay (JavaScript)

```javascript
const R=(x,h)=>((x<<h)|(x>>>((32-h)&31)))>>>0;
function pc(x){
 x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
 return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
}
function conv(a,b){
 const n=a.length,c=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a[i]&&b[j])c[(i+j)%n]+=a[i]*b[j]*(i+j>=n?-1:1);
 return c;
}
const cj=a=>a.map((_,i)=>i?-a[a.length-i]:a[0]);
const timesX=a=>a.map((_,i)=>i?a[i-1]:-a.at(-1));
const norm=a=>conv(a,cj(a)).map((x,i)=>i%2?0:2*x).join(",");
function run(q,w){
 const h=q/2,C=w/h,base=C+1,bins=new Map();
 for(let x=0;x<base**h;x++){
  let t=x;const d=[];
  for(let r=0;r<h;r++){d.push(t%base-C/2);t=Math.floor(t/base)}
  if(d.some(v=>v)){const k=norm(d);if(!bins.has(k))bins.set(k,[]);bins.get(k).push([x,d,cj(d)])}
 }
 const rev=new Map();
 for(const v of bins.values())for(const [e,a,ca] of v)for(const [o,b,cb] of v)
  if(conv(a,cb).join(",")===timesX(conv(ca,b)).join(",")){
   if(!rev.has(o))rev.set(o,[]);rev.get(o).push(e);
  }
 const sel=Array.from({length:q},(_,r)=>{
  const A=Array.from({length:C+1},()=>[]);
  for(let mask=0;mask<1<<(32/q);mask++){
   const j=pc(mask);if(j>C)continue;let x=0;
   for(let s=0;s<32/q;s++)if(mask>>s&1)x|=1<<(r+q*s);
   A[j].push(x>>>0);
  }return A;
 });
 function gen(t,f){
  const A=[];for(let r=0;r<h;r++){
   const j=t%base;t=Math.floor(t/base);const a=[];
   for(const x of sel[r][j])for(const y of sel[r+h][C-j])a.push((x|y)>>>0);
   A.push(a);
  }
  function go(i,x){if(i===h){f(x);return}for(const a of A[i])go(i+1,(x|a)>>>0)}
  go(0,0);
 }
 const signature=x=>{
  let k=0;for(let s=2;s<=16;s+=2)k=17*k+pc(x&R(x,s));return k;
 };
 let pairs=0,witness=0,rows=0;const cache=new Map();
 for(const [o,es] of rev){
  const bank=new Map();gen(o,b=>{
   rows++;const k=signature(b);if(!bank.has(k))bank.set(k,[]);bank.get(k).push(b);
  });
  for(const i of es){
   if(!cache.has(i)){
    const e=[];gen(i,x=>{
     for(let s=1;s<32;s++)if(R(x,s)<x)return;
     e.push([x,signature(x),R(x,16)===x]);
    });cache.set(i,e);
   }
   for(const [x,k,half] of cache.get(i)){
    const l=bank.get(k);if(!l)continue;
    for(const y of l){
     if(half&&R(y,16)===y)continue;pairs++;let ok=true;
     for(let s=0;s<16;s++)if(pc(x&R(y,(-s)&31))!==pc(x&R(y,s+1))){ok=false;break}
     if(ok)witness++;
    }
   }
  }
 }
 return [q,w,rev.size,rows,pairs,witness];
}
const out=[run(8,8),run(8,16),run(16,16)];
if(JSON.stringify(out)!=="[[8,8,24,221184,0,0],[8,16,120,9857920,24084480,0],[16,16,432,371712,65536,0]]")throw Error(JSON.stringify(out));
console.log(out);
```

The certificate establishes the finite universal bank for arbitrary binary words. It does not identify which clocks occur as physical Rule 30 stripes, nor assert an all-ratio theorem.
