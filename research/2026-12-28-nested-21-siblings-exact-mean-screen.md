# Exact mean screen of the four nested order-21 regular tournaments

Follow-up to [balanced complementary-cut mean and real-hull check](https://github.com/eliottcassidy2000/math/commit/eb559339e1eefd94dd29755618c4ecf1e12a1688). This is a screen for order-23 children, not a claim of integer-image intersection. Mask convention: lexicographic unordered pairs (i,j), i<j, bit 1 denotes i→j. Each pair has H difference exactly two. The five-register theorem applies with n=21,m=10, D=143640, D alpha=37620, D f=19800. The exact mean numerator is 52560 H+53460 G2+19800 G3+39600 sum H(T-v)+17820 sum G2(T-v).

For each sibling the complete parent DP gives the following exact ledger. The mean difference is respectively 112677708862942560/143640 and 235421080206644160/143640. The first pair is closer in mean (~7.84445e11 vs ~1.63897e12), but there is no implied order of the attainable integer images or even guarantee of hull overlap. The earlier n=19 results warn against treating mean separation as a certificate.

```json
[
  [
    {
      "n": 21,
      "mask": "1114692762844675122797754679403509359937038509087567474884978987",
      "H": "123262898387719",
      "B1": "2039874449034418",
      "B2": "16379693995970206",
      "G2": "4751658213564236",
      "G3": "92442445166820309",
      "card": "234454009671209",
      "G2card": "8613867540671504",
      "D": "143640",
      "num": "2253646258697190763080",
      "mean": 15689545103711994
    },
    {
      "n": 21,
      "mask": "1372995693530712565673130033998669028714722813038605470962981461",
      "H": "123262898387717",
      "B1": "2039875131013778",
      "B2": "16379708768046626",
      "G2": "4751658895543552",
      "G3": "92442474942442143",
      "card": "234651733425817",
      "G2card": "8619716128340080",
      "D": "143640",
      "num": "2253758936406053705640",
      "mean": 15690329548914324
    }
  ],
  [
    {
      "n": 21,
      "mask": "1377828866059589239546285566236927369410507005036680528696551723",
      "H": "123279724390635",
      "B1": "2039952105436794",
      "B2": "16379786719735398",
      "G2": "4752106042030764",
      "G3": "92448503310175521",
      "card": "234283218867329",
      "G2card": "8608698557820992",
      "D": "143640",
      "num": "2253692160629928040680",
      "mean": 15689864666039600
    },
    {
      "n": 21,
      "mask": "1373409787618302693204577995719493467768648224713632263873927765",
      "H": "123279724390637",
      "B1": "2039991404439314",
      "B2": "16379958051005618",
      "G2": "4752145341033328",
      "G3": "92449539219501687",
      "card": "234656909137489",
      "G2card": "8619810287123632",
      "D": "143640",
      "num": "2253927581710134684840",
      "mean": 15691503632067216
    }
  ]
]
```

Replay uses layer-indexed endpoint states, storing 0,1,2 wrong adjacent arc counts, with exact-integer checks per state; nonnegative partial sums are safe if final sum is safe. The entire n=21 B2 total is accumulated into BigInt. The marked deletion G2 register comes from disjoint subset convolution. The previously verified n=19 case has mean numerator 11465934812586750816.

```js

function aggregate(n,mask){let M=1<<n,full=M-1,inM=Array(n).fill(0),bit=0,mm=BigInt(mask);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,bit++)if(mm>>BigInt(bit)&1n)inM[j]|=1<<i;else inM[i]|=1<<j;
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
let size=[1];for(let k=1;k<=n;k++)size[k]=size[k-1]*(n-k+1)/k;let sets=size.map(x=>new Uint32Array(x)),count=new Uint32Array(n+1),rank=new Uint32Array(M);for(let s=0;s<M;s++){let k=pc(s),r=count[k]++;rank[s]=r;sets[k][r]=s}let cap=Math.max(...size.map((x,k)=>x*k)),P=Array.from({length:3},()=>new Float64Array(cap)),C=Array.from({length:3},()=>new Float64Array(cap)),t0=new Float64Array(M),t1=new Float64Array(M),B2=0n;
for(let k=1;k<=n;k++){let ix=0;for(let s of sets[k]){let s0=0,s1=0;for(let a=s;a;a&=a-1){let b=a&-a,v=31-Math.clz32(b),r=s^b;if(k===1){C[0][ix]=1;C[1][ix]=C[2][ix]=0;s0++;ix++;continue}let base=rank[r]*(k-1),good=r&inM[v],g0=0,g1=0,g2=0;for(;good;good&=good-1){let ub=good&-good,id=base+pc(r&(ub-1));g0+=P[0][id];g1+=P[1][id];g2+=P[2][id]}let h1=g1+t0[r]-g0,h2=g2+t1[r]-g1;C[0][ix]=g0;C[1][ix]=h1;C[2][ix]=h2;s0+=g0;s1+=h1;if(!Number.isSafeInteger(h2))throw Error('unsafe state');if(k===n)B2+=BigInt(h2);ix++}if(!Number.isSafeInteger(s0)||!Number.isSafeInteger(s1))throw Error('unsafe sum');t0[s]=s0;t1[s]=s1}let t=P;P=C;C=t}
let H=BigInt(t0[full]),B1=BigInt(t1[full]),card=0n,G2card=0n;t0[0]=1;for(let v=0;v<n;v++){let s=full^(1<<v),g=0;card+=BigInt(t0[s]);for(let t=s;;t=(t-1)&s){let z=t0[t]*t0[s^t];if(!Number.isSafeInteger(z))throw Error('unsafe product');g+=z;if(!t)break}if(!Number.isSafeInteger(g))throw Error('unsafe card');G2card+=BigInt(g)}let G2=BigInt(n+1)*H+B1,G3=BigInt((n+1)*(n+2)/2)*H+BigInt(n+1)*B1+B2;let m=(n-1)/2,D=BigInt(n*(n-1)*(n-2)*(n-3)),a=BigInt(m*(m+1)*(n-2)*(n-3)),f=BigInt(2*m*m*(m-1)*(m+1)),num=(3n*f-D/BigInt(n))*H+3n*(a-f)*G2+f*G3+2n*f*card+(a-f)*G2card;return Object.fromEntries(Object.entries({n,mask,H,B1,B2,G2,G3,card,G2card,D,num}).map(([k,v])=>[k,typeof v==='bigint'?String(v):v]).concat([['mean',Number(num)/Number(D)]]))}
return aggregate
for(const pair of [["1114692762844675122797754679403509359937038509087567474884978987","1372995693530712565673130033998669028714722813038605470962981461"],["1377828866059589239546285566236927369410507005036680528696551723","1373409787618302693204577995719493467768648224713632263873927765"]])for(const mask of pair)console.log(aggregate(21,mask));
```

Connections: joint singleton/component packing statistic (the deletion terms differentiate singleton fugacity); named H-gap integer fiber versus real hull; exact complement convolution maintains marked deletions without recomputing 21 independent DPs. No unrestricted tournament path-count conjecture is established.
