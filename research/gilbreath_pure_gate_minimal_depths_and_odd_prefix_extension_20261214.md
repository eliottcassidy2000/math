# Exact small depths for pure Pascal interactions and a shorter all-order extension

Use the [pure interaction bridge criterion](https://github.com/eliottcassidy2000/math/blob/00adc4548fe96a58fd670df7d9658187898d9b64/research/gilbreath_all_order_pure_gate_carries_20261214.md). At one weight-two source and r marked gates, encode the r+1 consecutive path segments by nonnegative pairs (x_i,y_i) of strictly positive total duration. Each individual segment must have an odd binomial coefficient (x_i & y_i=0). A segment run of length ℓ from 2 through r must have binomial valuation at least ℓ; this is exactly pure AND **after subtracting the flat value**. If the flat term itself must be zero modulo 2^(r+2), impose the same condition on the full run of length r+1. These conditions price all lower-order coefficients, not just a check of the full mixed difference.

## Exact minima in the low orders

| Order r | Reference-subtracted depth | Zero-flat depth |
|---:|---:|---:|
|1|2|4|
|2|5|10|
|3|13|22|
|4|25|34|
|5|42|64|
|6|73|128|
|7|not tested here|256|

For r=1 with arbitrary flat term, two nonempty segments on one rail give depth 2 and no smaller depth is possible. For r>=2 use the known lower bounds 2^r+1 and 2^(r+1) respectively; these follow by counting the maximum possible binary carries in a run and, in the reference-subtracted case, leaving a nonempty segment outside a longest proper run. The finite search below starts at these lower bounds and checks every pair of endpoints up to rail exchange. At order 5 and above in the checked zero-flat table the bare valuation lower bound is **attained**. For instance order 7 uses
```
(0,88),(14,0),(0,5),(1,14),(6,0),(0,12),(24,0),(0,92)
```
at depth 256. It is important not to identify this with the reference-subtracted minimum.

## An odd-first prefix extension improves the all-order constant

Suppose a zero-flat seed has odd duration of its first segment. Double both rails of every segment, add 1 to the x component of the first doubled segment, and prepend the new segment (0,1). The first doubled segment remains odd as a binomial because its y low bit was zero. All runs that do not include the prepended segment preserve their old valuation: doubling shifts the carry diagram, and if the modified first old segment is present its new isolated x low bit creates no carry without the prepended y low bit.

A run that includes the new first segment and at least one old segment is a prefix. There is one new carry at bit zero (both rails have low bit one), and the high bits now add with an extra incoming carry. Carry propagation is monotone with respect to this incoming carry, so every old carry still occurs. A prefix containing two or more old segments therefore satisfies its length threshold. If it contains just one old segment, its odd duration guarantees a one in at least one rail at the first high bit, so the incoming carry produces the needed **second** carry. This proves a zero-flat construction one order higher at depth 2N+2, again with first duration one.

An odd-first order-seven seed is
```
(0,1),(2,101),(0,9),(9,0),(1,6),(1,0),(17,110),(1,0)
```
of depth 258. Consequently, for every r>=7 the zero-flat minimum lies between
```
2^(r+1)  and  (65/32)·2^r−2.
```
The prior all-order upper bound was 3·2^r−2. This new constant is only 65/64 times the lower bound. The argument does not prove the exact asymptotic constant or infer physical prime comparisons from the frozen geometry.

## Reproducible finite certificate

Every node keeps two prefix rails P,Q. When a prefix is added, all runs ending there are checked, and the remaining known aggregate suffix is checked at its duration in number of segments. The suffix check only prunes impossible branches. At total depth N, I is the total x rail; swap symmetry permits I≤N/2. Popcount differences are exactly Kummer's carry count.
```js
function minDepth(r,lo,hi,flat,odd=false){
 const n=r+1,B=new Uint8Array(hi+1);for(let x=1;x<=hi;x++)B[x]=B[x&(x-1)]+1;
 const v=(x,y)=>B[x]+B[y]-B[x+y];
 for(let N=lo;N<=hi;N++)for(let I=0;I<=N/2;I++){
  if(flat&&v(I,N-I)<n)continue;
  const X=[0],Y=[0];let w=null;
  function f(P,Q,i){
   if(i===n){w=X.slice(1).map((x,j)=>[x-X[j],Y[j+1]-Y[j]]);return true;}
   for(let x=0;x<=I-P;x++)for(let y=0;y<=N-I-Q;y++){
    const leftover=N-P-Q-x-y;
    if(!(x+y)||(x&y)||leftover<n-i-1||(i===n-1&&leftover)||(!i&&odd&&!((x+y)&1)))continue;
    if(n-i-1>1&&v(I-P-x,N-I-Q-y)<n-i-1)continue;
    let ok=true;
    for(let k=0;k<i;k++){const len=i+1-k;
     if((flat||len<n)&&v(P+x-X[k],Q+y-Y[k])<len){ok=false;break;}}
    if(!ok)continue;
    X.push(P+x);Y.push(Q+y);if(f(P+x,Q+y,i+1))return true;X.pop();Y.pop();
   }return false;
  }
  if(f(0,0,0))return [N,w];
 }
 return null;
}
for(const [r,N] of [[2,5],[3,13],[4,25],[5,42],[6,73]])
 if(minDepth(r,2**r+1,N,false)?.[0]!==N)throw Error("reference subtraction");
for(const [r,N] of [[1,4],[2,10],[3,22],[4,34],[5,64],[6,128],[7,256]])
 if(minDepth(r,2**(r+1),N,true)?.[0]!==N)throw Error("zero flat");
```

Three archive routes: [Fano-scheme scope corrections](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fano-primes-snarks.md) for separating two minima that look superficially alike; [round observer necklaces](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-is-a-round-tournament-necklace-s523.md) for using and limiting the obvious symmetry reduction; and [the corrected covering minimum](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/SECOND-CORRECTION-covering-min-is-1-over-n-for-ALL-n-the-AP-scaled-by-smallest-prime-factor-opus-20260630.md) for why an extremal construction can fail to admit the best recursive extension. Here the odd-first property is precisely that extra extension mark.
