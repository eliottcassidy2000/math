# Eight signs per test suffice for a cubic-log Gilbreath budget

The earlier [sixteen-sign cube](https://github.com/eliottcassidy2000/math/blob/6faca1e258b64c4a10a01b4c0c61fb35f989b456/research/littlewood-gilbreath-three-cube-prime-odd-budget.md) gets a cubic logarithm from many directions within one depth band. Put those directions **above** the band scale instead. Each three-bit choice names its own disjoint band, so even a single odd driver there suffices. This halves the number of raw gap signs read per test and lets the mean-square argument use the whole block width for persistence.

## Disjoint bands and one arithmetic statistic

Fix P=2^m and an integer q≥3. Let A be the set of all q-bit addresses a with exactly three set bits, so M=|A|=binomial(q,3). Give an endpoint E enough preceding raw half-gaps g_i to read (max(A)+1)P of them. Write x_i=g_(E−i) mod 2. For a∈A and 0≤r<P set
```
s_a(E,r) = XOR_(b subset a) x_(bP+r).
```
Each test uses eight half-gap signs at fixed rank offsets. Lucas gives the depth block c_(aP+u) as the low Pascal transform of s_a(E,r), so the block [aP,(a+1)P) has an odd driver iff its test word is not identically zero. Different a give disjoint depth blocks. Put f(E)=Σ_(a,r) s_a(E,r)/(MP). Since one active block contributes at most P positive tests, there are at least ceil(M f(E)) distinct blocks with odd drivers. This is the high-digit version of the [aligned Pascal slices](https://github.com/eliottcassidy2000/math/blob/9b8c462ae83f5ee3e694e30adde457fc7c87a8cd/research/littlewood-gilbreath-rooted-disjoint-pascal-slice-budgets.md).

For each a, increasing E by one rank replaces one sample in an ordinary rolling interval of P bases, so f is 1/P-Lipschitz in endpoint rank. Apply the [persistence inequality](https://github.com/eliottcassidy2000/math/blob/ab0618fd44053afd43f4e046abe187682e2fedbf/research/littlewood-gilbreath-sliding-cube-mean-square-to-uniform.md) on any eligible interval I of length at least P+1:
```
S = sum_(E∈I)(f(E)−1/2)^2,
min_(E∈I) f(E) ≥ 1/2 − (3S/P)^(1/3).
```
For I=[N,2N], take P dyadic ≍N^θ with fixed 0<θ<1 and q=floor(log₂(N/P)). All reads fit, M≍log³ N, and either a uniform positive floor on f or the aggregate condition S=o(P) gives Ω(log³ N) odd drivers at depths ≥7P. In the latter formulation, expanding S only requires products of two eight-sign tests (at most **16** signed gap factors in prime rank), rather than up to 32 for the previous sliding statistic. The [named-offset Granville estimate](https://github.com/eliottcassidy2000/math/blob/b871d5132c39f7f62d26f7ca2d575494a5d2a64e/research/gilbreath-granville-named-cubes-and-local-sparse-word-normality.md) already provides the direct local floor in the random sieve model. It does not prove either arithmetic condition for the primes. Even a proof of the cube floor must be combined with a genuine height cap and control of late hot drivers to give Gilbreath.

## Fair-bit exact bank law

In the independent fair model, at a fixed endpoint all MP test bits are independent, not merely pairwise orthogonal. For one low address r, the forms for a∈A are rows of a triangular Pascal matrix restricted to distinct pivots a; different low addresses use disjoint inputs. Consequently f(E)·MP is exactly Bin(MP,1/2), and E[S]=|I|/(4MP) without any independence of endpoints. At P≍√N the fair expectation is already o(P).

At two endpoints separated by h≤P, P−h low lanes use exactly the same forms, while h lanes use two neighboring copies one stride P apart. On such a shifted lane, letting z mark one stride, the forms are (1+z)^a and z(1+z)^a. Their combined rank is |A ∪ (A+1)| since z(1+z)^a=(1+z)^(a+1)+(1+z)^a. Here |A ∩ (A+1)|=binomial(q−2,2): a and a+1 both have three bits exactly when a has just one trailing 1. Thus the two-endpoint joint bank rank is
```
PM + h (M − binomial(q−2,2)).
```
Shared physical tests and additional XOR dependencies must not be mistaken for independent endpoints.

## Finite consecutive-prime check

Each row includes every eligible endpoint through 1,000,000. The last column is the number of active depth bands guaranteed by the **direct** check, at each eligible endpoint, not the weaker count from the single aggregate S.

| P | q | Endpoints | Minimum odd-test fraction (exact) | Floor using only S, rounded down | Active bands |
|--:|--:|--:|--:|--:|--:|
|256|8|20,897|6,968/14,336|0.3461|56|
|512|7|20,641|8,771/17,920|0.3826|35|
|1,024|6|20,129|10,084/20,480|0.4200|20|
|4,096|4|17,057|8,081/16,384|0.4505|4|

At P=256 every tested prime endpoint carries at least 56 odd drivers, one in each named band; the earliest endpoint attaining the lowest aggregate parity fraction is 748,541. This calculation concerns true prime gaps but remains a finite statement.

## JavaScript replay
```js
function run(B,P,q){
 const z=new Uint8Array(B+1),g=[],pr=[];let last=0;
 for(let p=2;p<=B;p++)if(!z[p]){
  if(p*p<=B)for(let j=p*p;j<=B;j+=p)z[j]=1;
  if(p>2){if(last){g.push(((p-last)/2)&1);pr.push(p)}last=p}
 }
 const A=[];
 for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)for(let k=j+1;k<q;k++)A.push((1<<i)|(1<<j)|(1<<k));
 const N=g.length,start=(1+Math.max(...A))*P-1,W=A.length*P;
 const agg=new Uint32Array(N),active=new Uint16Array(N);
 for(const a of A){
  const V=[]; for(let s=a;;s=(s-1)&a){V.push(s*P);if(!s)break}
  const h=new Uint8Array(N);let window=0;
  for(let i=a*P;i<N;i++){let b=0;for(const v of V)b^=g[i-v];h[i]=b;window+=b-(i>=P?h[i-P]:0);
   if(i>=start){agg[i]+=window;active[i]+=Number(window>0)}}
 }
 let lo=Infinity,e0=-1,energy=0,minActive=A.length;
 for(let i=start;i<N;i++){
  if(agg[i]<lo){lo=agg[i];e0=i}
  energy+=(2*agg[i]-W)**2;
  minActive=Math.min(minActive,active[i]);
 }
 let exact=0;
 for(const a of A) for(let r=0;r<P;r++){
  let b=0;for(let s=a;;s=(s-1)&a){b^=g[e0-r-s*P];if(!s)break}exact+=b;
 }
 if(exact!==lo)throw Error("count");
 return {P,q,bands:A.length,n:N-start,lo,W,minPrime:pr[e0],minActive,energyNumerator:energy,
     energyDenominator:4*W*W,floor:0.5-Math.cbrt(3*energy/(4*W*W*P))};
}
for(const [P,q] of [[256,8],[512,7],[1024,6],[4096,4]])console.log(run(1000000,P,q));
```
