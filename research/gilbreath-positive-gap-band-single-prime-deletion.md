# The positive Gilbreath gap band survives every passing one-prime deletion through two million

Dropping zero from the input domain matters: no physical next prime has half-gap zero. In particular the only apparent reverse-interval failure after a locally passing one-prime deletion below two million is **not** a failure of the positive interval. This is an exact finite result on rooted arrays of genuine primes with one deliberately omitted prime, not an assertion about arbitrary prime subsequences.

## Positive interval criterion

For chronological half-drivers a_i let U_i=1+sum_(j>i)a_j and U=1+sum_i a_i, as in the [gap-hole theorem](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md). If j is the rightmost index with a_j>U_j, the highest failed input below U is
```
H = sum_(i<j) a_i + a_j − U_j − 1.
```
There is no failed positive input through U exactly when there is no violation, or H=0. As all terms are nonnegative, the second alternative requires a_j=U_j+1 and every earlier a_i=0. In the physical odd-prime case with at least one half-driver a_0>0, so this requires j=0. Thus the necessary and sufficient test for every x=1,...,U to pass is:
```
a_0<=U_0+1,    a_i<=U_i for every i>=1.
```
(The empty list also passes.) The sole extra unit of slack is at the first driver, and only when no deeper violation is present.

## The complete one-deletion test in the stated range

Starting at the exact prefix ending with q, skip its actual successor d, append the following prime r, and use the same right-edge recurrence. Require that the following genuine prime s also lies within the sieve. This gives **148,929** deletion choices with all q,d,r,s<=2,000,000.

- Four fail immediately at r, all with new leading value 3: (q,d,r)=(3,5,7), (5,7,11), (7,11,13), (19,23,29).
- Of the **148,925** that pass immediately, **all** new edges accept every *positive* next half-gap up to their own ceiling. All also pass at the actual following s.
- Exactly one immediately passing deletion loses the artificial zero input. It is (29,31,37), with chronological new drivers (4,1,0,0,0,0,0,0,1) and ceiling 7. The passing set is exactly {1,...,7}; H=0. The [initial counterfactual example](https://github.com/eliottcassidy2000/math/blob/e9d3f989bc4db3e87287edbc7313dbcd6f4a6da3/research/gilbreath-prime2-reverse-fold-gap-interval.md) and the [deepest nonbinary parity test](https://github.com/eliottcassidy2000/math/blob/29cf790490671105a2844e76a70090321c42f6bf/research/ramanujan-gilbreath-last-nonbinary-gate-two-parity-balances.md) both detect loss of the zero-anchored interval. The positive band distinguishes that loss from a real prospective gap failure.

The number four also appears as the number of order-four tournament isomorphism types, but neither the deletion configurations nor the counts in this result identify these carriers.

## Exact replay

Start from the verified packed update for the true prime prefix. For the counterfactual branch, do not mutate that edge. Simulate the skipped-prime carry, and in parallel feed the emitted drivers to the continuation carry for s. Once both carries and the old remaining tail are binary, subsequent values stay binary. Count new binary drivers only until they cover every preceding scalar driver by themselves; if the suffix ends first, count it exactly and apply the backward test through the saved scalar drivers. An independent literal replay through 10,000 gives exactly the same four immediate failures and singleton loss of zero.

```js
function run(limit,audit=0){
 const C=new Uint8Array(limit+1),P=[];for(let p=2;p<=limit;p++)if(!C[p]){P.push(p);for(let q=p*p;q<=limit;q+=p)C[q]=1;}
 const W=new Uint32Array((P.length+63)>>5), A=new Int32Array(P.length+1);
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const pref=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 let checked=0,holesAlt=[],firstBad=[],delayOne=[];let L=0,hot=-1,actualBad=0,partialBad=0,holes=[],firstAlways=0,minMargin=[Infinity],maxNext=[0],tightActual=[Infinity], audited=0,old=[3,1], maxCap=[0], worstRatio=[Infinity];
 for(let n=2;n<=P.length;n++){
   const g=n<P.length?(P[n]-P[n-1])/2:null;

 if(n+2<P.length){
 const x0=(P[n+1]-P[n-1])/2,y0=(P[n+2]-P[n+1])/2;
 let x=x0,y=y0,i=0, r=[],tot=0,Ualt=0;
 const get=i=>i<=hot?A[i]:(W[i>>>5]>>>(i&31))&1;
 for(;i<L&&(i<=hot||x>1);i++){r.push(x);y=Math.abs(y-x);x=Math.abs(x-get(i));}
 const suffixBeg=i, hotMax=Math.max(1,...r);
 for(;i<L&&(tot<hotMax || y>1);i++){tot+=x;y=Math.abs(y-x);x=Math.abs(x-get(i));}
 // Past the scalar cutoff both x and tail are binary. If y is still hot,
 // the loop reached the very end; otherwise it cannot leave {0,1}.
 // If tot already neutralizes every scalar driver, further ones are irrelevant.
 if(i===L)tot+=x;
 if(i<L || x<=1){
    let S=1+tot,j=r.length-1,breakAt=-1;for(;j>=0;j--){if(r[j]>S&&breakAt===-1)breakAt=j;S+=r[j];}
    if(i<L && breakAt!==-1) throw Error("premature stop");
    if(i===L && breakAt!==-1){holesAlt.push([P[n-1],P[n],P[n+1],breakAt,S,r[breakAt]]);}
    if(i===L && Math.abs(y-x)>1) delayOne.push([P[n-1],P[n],P[n+1],P[n+2],Math.abs(y-x)]);
 }else firstBad.push([P[n-1],P[n],P[n+1],x]);
 checked++;
 }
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
 return {checked,holesAlt,firstBad,delayOne,primes:P.length,last:P.at(-1),holesCount:holes.length,holes:holes.slice(0,40),firstAlways,minMargin,actualBad,partialBad,maxNext,tightActual,worstRatio,maxCap,audited};
}
const r=run(2000000,4200);
if(r.checked!==148929 || r.holesAlt.length!==1 || r.firstBad.length!==4 || r.delayOne.length!==0 ||
   JSON.stringify(r.holesAlt[0])!==JSON.stringify([29,31,37,0,7,4]))
  throw Error(JSON.stringify(r));
console.log(r.checked,r.firstBad,r.holesAlt,r.delayOne);
```
