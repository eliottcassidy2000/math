# Gilbreath's leading one: exact gap-hole criterion and actual prime prefixes

**Result.** For a right diagonal of half-gap drivers, the allowed next half-gaps are exactly the entire interval from zero to their known upper ceiling if and only if no driver exceeds one plus its remaining suffix sum. The rightmost excess, when present, exactly determines the highest missing gap. On all 148,932 prefixes ending at odd primes at most 2,000,000, there was no excess. In this range the result certifies *every* hypothetical even next gap up to the prefix-specific ceiling, not merely the actual next gap or two parity representatives. The infinite prime conjecture remains open.

## Exact first escape and highest hole

Let q be the last odd prime of a verified prefix of the full triangle starting at 2. Its right edge is q, 2a_0,...,2a_(L-1),1. Appending q+2x, with integer x>=0, gives a new leading apex |2F(x)-1|, where F is the chronological composition of f_i(z)=|z-a_i|. This is 1 exactly when F(x)<=1. The x=0 case is a diagnostic, not a prime gap.

For each i put U_i=1+sum_(j>i) a_j and put U=1+sum_i a_i. The earlier [aperiodic edge ceiling](https://github.com/eliottcassidy2000/math/blob/41f86dda01fe2e2ac5320cc2c8200039006303df/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md) gives U as the greatest passing x: above U every subtraction is on the plus branch and the output is x-(U-1). The remaining issue is holes *below* U.

Start with the passing set {0,1} and pull it back through the maps in reverse order. If the suffix passing set is [0,U_i], its preimage under f_i is [0,a_i+U_i] when a_i<=U_i, and [a_i-U_i,a_i+U_i] otherwise, in nonnegative integers. Once there is a hole h below the maximum, a_i+h is a hole below the next maximum. Thus the full passing set is [0,U] **if and only if a_i<=U_i for every i**.

More precisely, let j be the largest index with a_j>U_j. At the j pullback the accepted upper interval has length 2U_j+1 and the highest hole is a_j-U_j-1. At every earlier pullback the highest hole shifts by the new a_i: for x at or above a_i the argument is x-a_i, while for x<a_i it is impossible to create a higher hole than a_i+h. Hence the highest missing x is exactly U-2U_j-1, and the consecutive passing interval at the top is [U-2U_j,U]. Example: drivers (2,5,1) have cap 9 and highest hole 4; (2,5,1) passes every x from 5 to 9.

This also gives an exact forward receipt. For x<=U, the first step where the current value leaves the relevant ceiling must be a reflection at a dominating driver a_i>U_i, with its input z<a_i-U_i. The forward value becomes a_i-z>U_i. All later steps are pure subtraction because that value exceeds even the sum of the remaining drivers. The new half-gap apex is exactly 1+a_i-U_i-z. If no lower gate is crossed, the apex remains 1 in the full prime triangle. Thus, beyond the verified range, a first failure must either exceed the total ceiling or cross one of these explicitly named lower gates. A comparison against the largest admissible x alone cannot rule out the second case.

## Actual consecutive primes

A prime sieve through 2,000,000 gives 148,933 primes, ending at 1,999,993. For every odd endpoint independently of its actual next gap, the backward test found **zero dominating drivers**. The smallest margin U_i-a_i was zero, first at q=29 for a_0=3 and U_0=3 (so strict inequality would be an incorrect criterion). The largest observed ceiling was 75,146 at q=1,987,789. The largest actual next half-gap was 66, from q=1,357,201, where its independently computed ceiling was 52,161. All actual appends within the sieve were certified. The final endpoint's ceiling test is included, but no next prime outside the sieve was needed.

The replay uses the [packed right-edge update](https://github.com/eliottcassidy2000/math/blob/8df4f1727dea76d02e7046e730b81e13d415da81/research/gilbreath-packed-right-edge-midpoint-two-million.md). Every binary driver automatically passes the dominance test, so the whole stored binary tail is accounted for by one population count (summed over its words). Scalar audit uses literal right-edge integer recurrence for the first 4,199 checked endpoints and explicitly enumerates 11,949 candidate half-gaps at the early endpoints.

The [Shiu-annulus result](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165) gives unconditional qualitative growth of the ceiling, but does not give a bound relative to the actual next prime gap or a uniform dominance veto over depths. The two tests here isolate those distinct missing steps. In particular the no-hole observation is finite, not a consequence of periodic parity or prime-wheel admissibility.

## Replay (JavaScript)
```js
function run(limit,audit=0){
 const C=new Uint8Array(limit+1),P=[];for(let p=2;p<=limit;p++)if(!C[p]){P.push(p);for(let q=p*p;q<=limit;q+=p)C[q]=1;}
 const W=new Uint32Array((P.length+63)>>5), A=new Int32Array(P.length+1);
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const pref=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 let L=0,hot=-1,actualBad=0,partialBad=0,holes=[],firstAlways=0,minMargin=[Infinity],maxNext=[0],tightActual=[Infinity], audited=0,old=[3,1], maxCap=[0], worstRatio=[Infinity];
 for(let n=2;n<=P.length;n++){
   const g=n<P.length?(P[n]-P[n-1])/2:null;
   let x=g??0,j=0,nextHot=-1,suffix=0,rightmost=-1,rows=[];
   while(j<L && (j<=hot || x>1)){
     const k=j>>>5,w=W[k],r=Math.min(L-j,32);let v=0;
     for(let b=0;b<r;b++){const i=j+b,a=i<=hot?A[i]:(w>>>b)&1;if(i<=hot)rows.push(a);else suffix+=a;A[i]=x;if(x>1)nextHot=i;else v|=x<<b;x=Math.abs(x-a);}
     W[k]=v;j+=r;
   }
   for(;j<L;){const k=j>>>5,b=Math.min(L-j,32),mask=b===32?-1:(1<<b)-1,w=W[k]&mask;
     suffix+=pop(w);const v=pref(w);W[k]=((v<<1)^(x?-1:0))&mask;x^=(v>>>(b-1))&1;j+=b;}
   let K=1+suffix,band=0,largestHole=-1;
   for(let i=rows.length-1;i>=0;i--){const a=rows[i],margin=K-a;if(margin<minMargin[0])minMargin=[margin,P[n-1],i,a,K];
     if(a>K&&rightmost===-1){rightmost=i;band=2*K+1;largestHole=a-K-1;}
     else if(rightmost!==-1)largestHole+=a;
     K+=a;}
   if(audit&&n<=audit){const aa=old.slice(1,-1).map(x=>x/2);if(aa.length!==L||1+aa.reduce((a,b)=>a+b,0)!==K)throw Error("cap "+n);
      let H=1,bad=-1;for(let i=L-1;i>=0;i--){if(aa[i]>H&&bad===-1)bad=i;H+=aa[i];}if(bad!==rightmost)throw Error("hole "+n);
      if(n<200){let hs=[];for(let z=0;z<=K;z++){let t=z;for(const a of aa)t=Math.abs(t-a);if(t>1)hs.push(z);}if((hs.at(-1)??-1)!==largestHole)throw Error("literal "+n);audited+=K+1;}
      if(g!==null){let t=P[n],nn=[];for(const a of old){nn.push(t);t=Math.abs(t-a);}nn.push(t);if(t!==Math.abs(2*x-1))throw Error("apex "+n);old=nn;}
   }
   if(K>maxCap[0])maxCap=[K,P[n-1]];
   if(rightmost!==-1){holes.push([P[n-1],rightmost,K,largestHole,band]);firstAlways=P[n-1];}
   if(g!==null){
     if(g>K || (rightmost!==-1 && g<=largestHole))partialBad++;
     if(x>1)actualBad++;
     if(g>maxNext[0])maxNext=[g,P[n-1],K];
     if(K-g<tightActual[0])tightActual=[K-g,P[n-1],g,K];
     if(K/g<worstRatio[0])worstRatio=[K/g,P[n-1],g,K];
     A[L]=x;if(x>1)nextHot=L;const mask=1<<(L&31),k=L>>>5;W[k]=(W[k]&~mask)|(x===1?mask:0);L++;hot=nextHot;
   }
 }
 return {primes:P.length,last:P.at(-1),holesCount:holes.length,holes:holes.slice(0,40),firstAlways,minMargin,actualBad,partialBad,maxNext,tightActual,worstRatio,maxCap,audited};
}
console.log(run(2000000,4200));
```
