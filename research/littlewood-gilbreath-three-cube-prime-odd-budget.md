# Sixteen named gap signs can buy a cubic-log deep-driver budget

Following the [exact two-block repetition/edit criterion](https://github.com/eliottcassidy2000/math/blob/45e3d38077c5a43c7fa4d033b5652980cef5575e/research/weil-gilbreath-constant-dyadic-band-exact-gap-edit-distance.md), one can test **higher variations** of the aligned block difference rather than just its Hamming weight. On actual consecutive primes through 1,000,000, at least 49.46% of all tested three-dimensional faces are odd at every eligible endpoint for block width 4,096. This is a finite check. A uniform positive lower bound for a growing width would imply a cubic-logarithmic control budget beyond that width, enough to pay a Cramér-scale height cap if a separate argument puts all hot drivers above that band.

## Exact deterministic inequality

Let P=2^m. At one endpoint let x_r be the parity of the raw half-gap r steps back, and c_t the parity of the right-edge control at depth t. All 2P bits must be available. Put s(r)=x_r XOR x_(P+r), 0≤r<P. Lucas's theorem gives c_(P+u)=XOR_(r subset u)s(r). The Boolean Pascal transform is an involution, so the unique multilinear polynomial for s as a function of the m address bits has monomial X^u with coefficient c_(P+u).

For a d-set T of address bits and base address r with r&T=0, count the face (T,r) if the XOR of s(r+v) over all submasks v of T is 1. Write N_d for the count out of binomial(m,d)·2^(m−d), and f_d for its fraction. These are named arithmetic tests on 2^(d+1) raw gap signs; for d=3 that means 16 signs per test, at rank offsets with three independent dyadic axes and the fourth axis P.

A monomial of degree k can contribute only when T is contained in its support. Its parity on a face is then 1 exactly if all k−d of the remaining variables in that support equal 1. It contributes to binomial(k,d)·2^(m−k) faces. The support of the XOR cannot exceed the union of these monomial supports. Since binomial(k,d)·2^(d−k) attains its maximum at k=2d−1 and 2d (restrict to k≤m), the number K of odd c in depths [P,2P) satisfies
```
K ≥ [2^d binomial(m,d) / binomial(2d,d)] f_d.
```
Ceil the result when using integer counts. In particular K ≥ (2/5) binomial(m,3) f₃. Unlike the ordinary Hamming test, cubic variation ignores every constant, single-bit, and two-bit address polynomial. Arbitrarily changing e raw gap bits changes f_d by at most e/2^(m−d), because the corresponding changed s addresses each touch one face per T.

This also gives a simple analytic target: if for P dyadic of size n^θ, 0<θ<1, the mean product of the 16 gap signs is ≤1−η at every sufficiently large true endpoint, for fixed η>0, then K=Ω((log n)^3) on every one of those bands. No full independence, pointwise bound per offset or absolute cancellation is needed. It is still a signed correlation in **prime rank**, not an estimate for shifts of an integer argument to a prime indicator. Ordinary raw-gap word counts do not give it; see the [polylogarithmic-local countermodel](https://github.com/eliottcassidy2000/math/blob/c758b90edfa7eb9bdac5eac8ba30fae33c438742/research/littlewood-gilbreath-polylog-local-normality-late-failure.md).

For the connection to the actual wall, suppose separately that all half-gap controls and the incoming half-gap are bounded by B=O(log² n), and that every control of height >1 precedes depth P. The cubic band then supplies more than B units **after** each hot control, making every reverse-fold inequality a_i≤1+Σ_(j>i)a_j hold. The total entrance reaches the incoming half-gap too. This uses the [exact reverse-fold criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md). Neither the uniform cube sum, the genuine prime gap cap, nor the necessary late-heat control has been proved here. See [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1) for a different deterministic route using absence of long runs.

## All eligible true endpoints through 1,000,000

There are 78,496 half-gaps after 3, with last prime 999,983. At each width use every endpoint with 2P available raw gaps.

| P | Faces per endpoint | Minimum odd faces | First attaining prime | Endpoints attaining min | Cubic bound on odd controls |
|---:|---:|---:|---:|---:|---:|
|256|1,792|802|457,913|1|11|
|1,024|15,360|7,422|392,981|1|24|
|4,096|112,640|55,714|345,881|2|44|

The actual odd counts at the displayed minimizing endpoints are 108, 504, 2,020. Taking the cube count in place of the full Pascal transform loses information; the purpose is to reduce a uniform asymptotic budget to a fixed-order signed correlation. Each row of the census was checked by a direct face sum at its minimizing endpoint.

## Exact replay (JavaScript)

```js
function run(B,P){
 const z=new Uint8Array(B+1),g=[],pr=[];let last=0;
 for(let p=2;p<=B;p++)if(!z[p]){
  if(p*p<=B)for(let j=p*p;j<=B;j+=p)z[j]=1;
  if(p>2){if(last){g.push(((p-last)/2)&1);pr.push(p)}last=p}
 }
 const m=Math.log2(P),N=g.length,cut=2*P-1;
 const raw=Uint8Array.from(g,(x,i)=> i>=P ? x^g[i-P] :0);
 const sum=new Uint32Array(N),work=new Uint16Array(N);
 let cubeTypes=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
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
 let min=Infinity,amin=-1,hits=0;
 const bin=[];
 for(let t=cut;t<N;t++){
  if(sum[t]<min){min=sum[t];amin=t;hits=1}
  else if(sum[t]===min)hits++;
 }
 let count=0;for(let r=0;r<P;r++)bin.push(raw[amin-r]);
 for(let b=1;b<P;b*=2)for(let t=0;t<P;t++)if(t&b)bin[t]^=bin[t^b];
 count=bin.reduce((a,b)=>a+b,0);
 let direct=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
  const T=(1<<i)|(1<<j)|(1<<k);
  for(let r=0;r<P;r++)if(!(T&r)){let b=0;for(let s=T;;s=(s-1)&T){b^=raw[amin-r-s];if(!s)break}direct+=b}
 }
 if(direct!==min)throw Error("direct mismatch");
 return {P,gaps:N,cubeTypes,tests:cubeTypes*(P/8),min,prime:pr[amin],hits,oddAtMin:count,forced:Math.ceil(min*16/(5*P))};
}
for(const P of [256,1024,4096])console.log(run(1000000,P));
```
