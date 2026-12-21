# Exact mass versus parity mass on the first million Gilbreath right edges

The [146/151 exact budget replay](https://github.com/eliottcassidy2000/math/blob/9828de10f4cba8509585559588dd4059efb6f739/research/cauchy-gilbreath-million-right-edges-sharp-146-and-151.md) proves an unusually short finite certificate. I tested whether parity of the right-edge entries could likewise pay for the budget, **retaining the exact same demands**. It cannot at comparable width:

- The actual entry sums pay every demand within the first **151** entries (in agreement with the independent sharp replay).
- Counting right-edge odd entries instead of their magnitudes fails to pay **4,597 of the 1,048,576 demands** even after looking at up to **900** available positions. Ten successful edges first pay at position 900 exactly.
- One of those width-900 successes is the right edge ending at prime **181,361**, gap rank 16,439 from prime 3. The overload-side constraint at depth 37 demands 455 mass units; the next actual half-gap is only 13.

This is an obstruction to replacing the **deposit** of the append certificate by parity. It is not a proof that no different parity-based test works. The exact forward drivers and the following gap are held fixed on the **demand** side. In contrast, the [five older-parity packets](https://github.com/eliottcassidy2000/math/blob/bca53344804611631af7cc8089aae6fab04a2a7b/research/riemann-gilbreath-million-five-parity-packets.md) retain the recent magnitudes and substitute parity only for additional entries known to be binary.

## What the replay tests

For an edge d, let P_i be the sum strictly before depth i. The [last-overload criterion](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md) requires total mass at least max(max_(i:d_i>1)(P_i+2d_i), next half-gap)−1. The row-146 binary check ensures no deeper demanding drivers are missed; the code safely inspects depth below 200 and verifies that 145 is the largest observed nonbinary depth. Exact sums and counts of odd entries are both lower bounds on actual total mass. Thus their budgets are comparable without asserting predictive access to the demands or bounding the unseen tail.

The XOR reflection connection is literal: mod two the unsigned absolute difference is XOR, so odd-entry mass can be read from Pascal masks on the raw half-gap parities (equivalently indexed prime residues mod four). What is lost is the integer height of a driver, even after reading far more parity addresses. A useful next test is to replace exact deposited magnitudes with lower bounds from [Hardy's parity matching seam](https://github.com/eliottcassidy2000/math/blob/9403cc330b8748bfc61eda9b7c56f5a9eea0f987/research/hardy-gilbreath-parity-matching-seam.md), rather than dropping amplitude entirely.

```js
function run(Q=1048576,W=900,H=200) {
 const N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
 for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
 for(let i=3;i<=N&&p.length<=Q+1;i+=2)if(!s[i])p.push(i);
 if(p.length!==Q+2)throw Error(p.length);
 let edge=new Int32Array(W),freq=new Int32Array(W+1),freqP=freq.slice(),max=[0,0],witness=[[],[]],cool=-1,prefix=new Int32Array(W+1),par=prefix.slice(),bad=[0,0],worst=[0,0],joint=[];
 function lower(A,end,n){let lo=0,hi=end+1;while(lo<hi){let t=lo+hi>>1;if(A[t]>=n)hi=t;else lo=t+1;}return lo;}
 for(let j=0;j<Q;j++){
  let x=(p[j+1]-p[j])/2,y=x,kMax=Math.min(W,j+1),peak=0,pk=-1;
  for(let k=0;k<kMax;k++){
   let old=edge[k];edge[k]=y;
   if(y>1)cool=Math.max(k,cool);
   if(k<H&&y>1&&prefix[k]+2*y>peak){peak=prefix[k]+2*y;pk=k;}
   prefix[k+1]=prefix[k]+y;par[k+1]=par[k]+(y&1);y=Math.abs(y-old);
  }
  const z=(p[j+2]-p[j+1])/2,req=Math.max(z,peak)-1;
  const a=lower(prefix,kMax,req),b=lower(par,kMax,req);
  if(a>kMax)bad[0]++;else{freq[a]++;if(a>max[0]){max[0]=a;witness[0]=[j+1,p[j+1],z,peak,pk];}}
  if(b>kMax)bad[1]++;else{freqP[b]++;if(b>max[1]){max[1]=b;witness[1]=[j+1,p[j+1],z,peak,pk];}}
  if(edge[H]>1)throw Error('not binary');
 }
 return {Q,H,W,cool,max,witness,bad,sum:freq.map((x,i)=>x).reduce((a,b)=>a+b)};
}
const a=run();
if(a.cool!==145||a.max.join()!=="151,900"||a.bad.join()!=="0,4597"||a.sum!==1048576)
 throw Error(JSON.stringify(a));
console.log(a);
```
