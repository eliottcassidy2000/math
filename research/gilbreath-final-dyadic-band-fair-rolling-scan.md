# Exact fair scan law for the last dyadic Gilbreath band

The [weighted edit decoder](https://github.com/eliottcassidy2000/math/blob/2aa55a8f71d58499f41f019a75d74c0ce55a0b97/research/gilbreath-shifted-dyadic-band-exact-weighted-decode.md) gives a cost at each endpoint. For depths [N−R,N), where R and N are powers of two and R<N, there is a shortcut for the **whole chronological process**, not just the marginal law.

Let K=N/R and g_i be the consecutive half-gap parity tape indexed from oldest to newest. Define z_i as XOR of g_(i−bR) over 0≤b<K. At endpoint n the exact number of raw flips to make the final band monochromatic (either color) is

    D_n = sum of z_(n−r) over r=1,…,R−1.

Indeed Lucas factorization at width R splits off the high index K−1, whose high Pascal row reads all K blocks. Invert the low Pascal transform: the zero target forces every lane parity to zero; allowing either target color leaves lane 0 free. Each bad lane costs exactly one physical flip and lanes are disjoint. With weights, each bad lane costs its cheapest physical bit.

For independent fair raw bits, the chronological process z is itself independent and fair: conditional on all earlier raw inputs, the newest raw bit is a fresh fair XOR term. Thus the full D process is an ordinary overlapping Bernoulli window scan of length L=R−1. For a threshold t let p=Pr(Bin(L,1/2)≤t). A new low-cost episode opens from the preceding window precisely when the shared L−1 bits total t, the outgoing bit is one and the incoming bit zero. The onset probability is q=2^(−L−1) binom(L−1,t), with q=0 for t=L. In M windows the expected endpoint count is Mp, but the expected episode count is only p+(M−1)q. The latter is also a direct upper bound for the probability of at least one hit. This calculation needs no independence assumption on the overlapping window counts.

Through 1,000,000 there are 76,449 eligible endpoints for N=2048. Choosing t as the observed prime minimum:

| R | t | Actual endpoints | Actual episodes | Fair expected endpoints | Fair expected episodes |
|---:|---:|---:|---:|---:|---:|
| 1024 | 455 | 6 | 5 | 17.46 | 1.02 |
| 512 | 222 | 1 | 1 | 132.40 | 9.40 |
| 256 | 97 | 1 | 1 | 6.15 | 0.769 |

The fair scan has exact overlap clustering, not 76,449 independent trials. The actual counts are only a finite comparison: thresholds were chosen from the data, and the fair calculation is not a tail estimate on prime gaps. This is also distinct from the [fair one-endpoint multi-edit extreme](https://github.com/eliottcassidy2000/math/blob/51bd04636d652c4e313b1621e6d91e960feeb2a0/research/gilbreath-fair-pascal-disjoint-edit-gaussian-gumbel.md): here the objective is distance to a target band over chronological endpoints, not the biggest change in one row.

```js
function scan(g,R,K,t){
const z=[];for(let i=(K-1)*R;i<g.length;i++){let q=0;for(let b=0;b<K;b++)q^=g[i-b*R];z.push(q);}
let m=Infinity,hits=0,runs=0,onsets=0,weak=0,L=R-1,segs=[],sum=0,last=false;
for(let j=0;j<L;j++)sum+=z[j];
for(let j=L-1;j<z.length-1;j++){
if(j>=L)sum+=z[j]-z[j-L];let ok=sum<=t;if(ok&&!last)runs++;if(ok)weak++;last=ok;
if(sum<m){m=sum;hits=0;}if(sum===m)hits++;}
let p=2**(-L),cdf=0;// evaluate via logs below for large lengths
let logCh=0,atT=0,atC=0;for(let j=0;j<=t;j++){const mass=Math.exp(logCh-L*Math.log(2));cdf+=mass;if(j===t)atT=mass;logCh+=Math.log((L-j)/(j+1));}
const onset=atT*(L-t)/(2*L);
return [R,K,m,hits,runs,weak,(z.length-L)*cdf,cdf+(z.length-L-1)*onset,onset];
}
let B=1e6,C=new Uint8Array(B+1),g=[];
for(let p=2,last=0;p<=B;p++){
  if(C[p])continue;
  if(p*p<=B)for(let j=p*p;j<=B;j+=p)C[j]=1;
  if(p>2){if(last)g.push(((p-last)/2)&1);last=p;}
}
console.log([[1024,2,455],[512,4,222],[256,8,97]].map(([r,k,t])=>scan(g,r,k,t)));
```
