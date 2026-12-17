# A mean-square route to uniform deep Gilbreath charge

A [rank-aligned 16-sign correlation](https://github.com/eliottcassidy2000/math/blob/6faca1e258b64c4a10a01b4c0c61fb35f989b456/research/littlewood-gilbreath-three-cube-prime-odd-budget.md) need not be bounded separately at each prime endpoint. By dropping the lowest address directions, the same cube score becomes a sliding statistic with a deterministic persistence length.

## Persistence and the uniform consequence

Take P=2^m, keep only triples T among the highest r address bits (3≤r≤m), and put B=2^(m−r). At endpoint E with 2P raw half-gaps available, let f(E) be the fraction of odd cube tests, normalized by W=binomial(r,3)P/8. Each T has a base set of addresses with those three bits zero. Its base set is a union of intervals of length B. The underlying test at each physical base rank is independent of where the end of the observation window sits: it is the XOR with fixed offsets P and the three named dyadic steps.

Upon sliding E by one rank, each of those intervals replaces just one sample; the average changes by at most 1/B. Thus |f(E+h)−f(E)|≤|h|/B. This holds for every raw tape without fair-bit assumptions. In contrast, with the lowest direction kept, a one-rank shift can replace a constant fraction of the samples.

Let I be an interval of eligible endpoints of length ≥B+1, and S=Σ_(E∈I)(f(E)−1/2)^2. At a point of deficit δ=(1/2−f(E))_+, at least one direction stays in I for floor(δB) steps. In that direction the deficit at distance j is ≥δ−j/B. Summing its squared positive part, and lower-bounding the decreasing sum by an integral, gives S≥Bδ³/3. In particular
```
f(E) ≥ 1/2 − (3S/B)^(1/3)              for every E in I.
```

The odd-driver lower bound remains K≥(2/5) binomial(r,3) f(E). In the monomial argument only the number of allowable directions became smaller; the per-monomial maximum contribution is still at most (5/2)·P/8. Thus on I=[N,2N], take a common dyadic P≍N^θ for fixed 1/2<θ<1, and r=ceil((log₂ P)^α) for fixed 2/3<α<1 (for large N). Proving only S=o(B) over the genuine prime endpoints in I would give f≥1/2−o(1) uniformly, and K≫(log N)^(3α), exceeding a Cramér-scale height cap. Even S≤cB with any fixed c<1/24 suffices for a positive floor. This does not bound the late hot drivers or establish the needed arithmetic mean square.

## Fair benchmark and arithmetic gap

Under independent fair raw bits, every test averages 1/2. At one endpoint two tests are orthogonal after centering: a test is the sign character on its 16 physical addresses, and that support uniquely determines its three directions and base. The difference between maximum and minimum address is P+Σ_(t∈T)2^t, determining T; the minimum determines the base. Hence E[S]=|I|/(4W) exactly, without any endpoint independence. More generally, the covariance of scores at two endpoints is the number of tests matching in both physical support and orientation, divided by 4W². A fair-scale S=O(|I|/W) on actual primes would more than suffice for the chosen θ, because B=P^(1−o(1)).

Expanding S requires an average only of products of *two* short named sign tests, after removing their exact overlaps; these products have at most 32 gap signs. The correlations are in prime rank, not ordinary shifts of prime indicators. Existing [sieved random-model normality](https://arxiv.org/html/2612.17568v1) does not by itself give these actual-prime means, and [local word fairness can coexist with an all-even cube band before a synthetic failure](https://github.com/eliottcassidy2000/math/blob/266c296d641171bfb8200ea800094851e68b7e7b/research/gilbreath-local-normality-vanishing-cube-tests-before-pulse.md). The slide also gives a different observer from the [fair final-band rolling scan](https://github.com/eliottcassidy2000/math/blob/ff982860ee99d0a9dceb99a7c0df2adb9f8fb559/research/gilbreath-final-dyadic-band-fair-rolling-scan.md): here we use the geometry of retained bases and exact orthogonality, not joint independence of consecutive scores.

## Finite actual prime check

Every eligible endpoint through prime 1,000,000 (78,496 gaps after 3):

| P | r | B | S, exact rational shown below in replay | Fair expected S | Uniform lower bound from S, rounded down | Actual minimum f |
|--:|--:|--:|--:|--:|--:|--:|
|4,096|6|64|1.688835|1.716431|0.070|4,886/10,240|
|16,384|5|512|0.467120|0.558215|0.360|9,990/20,480|
|16,384|6|256|0.240391|0.279108|0.358|20,192/40,960|
|32,768|6|512|0.026824|0.039554|0.446|40,718/81,920|
|32,768|7|256|0.020314|0.022602|0.438|71,375/143,360|

For example, with P=32,768 and r=7, E spans 12,961 endpoints. The aggregate squared discrepancy alone gives a lower floor of 43.8% at every endpoint; the actual direct minimum is about 49.79%. This is finite evidence for the proposed estimate, not a proof of the infinite bound.

## Replay (JavaScript)

```js
function run(B,P,r){
 const z=new Uint8Array(B+1),g=[],pr=[];let last=0;
 for(let p=2;p<=B;p++)if(!z[p]){
  if(p*p<=B)for(let j=p*p;j<=B;j+=p)z[j]=1;
  if(p>2){if(last){g.push(((p-last)/2)&1);pr.push(p)}last=p}
 }
 const m=Math.log2(P),N=g.length,cut=2*P-1;
 const raw=Uint8Array.from(g,(x,i)=> i>=P ? x^g[i-P] :0);
 const sum=new Uint32Array(N),work=new Uint16Array(N);
 let cubeTypes=0;
 for(let i=m-r;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
  const T=(1<<i)|(1<<j)|(1<<k);
  const U=[];for(let s=T;;s=(s-1)&T){U.push(s);if(!s)break}
  for(let t=P+T;t<N;t++){let v=0;for(const s of U)v^=raw[t-s];work[t]=v}
  let margin=T;
  for(let b=1;b<P;b*=2)if(!(b&T)){
   margin+=b;
   for(let t=N-1;t>=P+margin;t--)work[t]+=work[t-b];
  }
  for(let t=cut;t<N;t++)sum[t]+=work[t];
  cubeTypes++;
 }
 let min=Infinity,amin=-1,hits=0; const width=P/2**r, W=cubeTypes*P/8; let numer=0, maxStep=0;
 const bin=[];
 for(let t=cut;t<N;t++){
  numer+=(2*sum[t]-W)**2; if(t>cut)maxStep=Math.max(maxStep,Math.abs(sum[t]-sum[t-1])); if(sum[t]<min){min=sum[t];amin=t;hits=1}
  else if(sum[t]===min)hits++;
 }
 let count=0;for(let r=0;r<P;r++)bin.push(raw[amin-r]);
 for(let b=1;b<P;b*=2)for(let t=0;t<P;t++)if(t&b)bin[t]^=bin[t^b];
 count=bin.reduce((a,b)=>a+b,0);
 let direct=0;
 for(let i=m-r;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
  const T=(1<<i)|(1<<j)|(1<<k);
  for(let r=0;r<P;r++)if(!(T&r)){let b=0;for(let s=T;;s=(s-1)&T){b^=raw[amin-r-s];if(!s)break}direct+=b}
 }
 if(direct!==min)throw Error("direct mismatch");
 return {P,gaps:N,cubeTypes,r,maxStep,slope:W/width,numer,denom:4*W*W,floor:1/2-Math.cbrt(3*numer/(4*W*W*width)),energy:numer/(4*W*W),fairMean:(N-cut)/(4*W),tests:cubeTypes*(P/8),min,prime:pr[amin],hits,oddAtMin:count,forced:Math.ceil(min*16/(5*P))};
}
for(const [P,r] of [[4096,6],[16384,5],[16384,6],[32768,6],[32768,7]])console.log(run(1000000,P,r));
```
