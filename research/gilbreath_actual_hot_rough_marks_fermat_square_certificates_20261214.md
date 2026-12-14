# The roughest actual hot marks have short difference-of-squares certificates

At the **one-short** reserve, [the recorded 106 hot prime squares and 553 hot near-balanced semiprimes](https://github.com/eliottcassidy2000/math/blob/e5852a30fbf3f6b3c8de5fcd83341c34deebaf30/research/gilbreath_actual_unpaid_prime_squares_maximal_factor_reach_20261214.md) evade nearby factor sharing in the most extreme cases. But **all 659 are rejected by a single direct square test**, without an anchor, factoring oracle, or look at any neighboring label. This certificate does not decide whether a square probe finds anything for an arbitrary unpaid address.

## The exact square certificate and its complementary geometry

For odd n, take a=ceil(√n) and test a²−n for an integer square b² with a−b>1. If the test passes, n=(a−b)(a+b) and both factors are proper. One can also start with the first a≥√n of the required parity: a odd when n≡1 mod 4, and a even when n≡3 mod 4. This is the first step of [Fermat's difference-of-squares method](https://eprint.iacr.org/2009/318.pdf). Failure produces no primality certificate.

If n=qr for odd primes q≤r, put m=(q+r)/2, d=(r−q)/2. The unadjusted first test works exactly when d²<2m−1, since then m−1<√n≤m. The parity-adjusted first test works exactly when d²<4m−4, by testing the preceding allowed value m−2. These equivalences use the uniqueness of a prime semiprime's nontrivial factor pair. The arithmetic price of clearance is explicit:
```
m−√n = d²/(m+√n)
      = (√n/2)(ρ+ρ^(-1)−2),   ρ=q/√n.
```
The nearest distinct odd labels sharing a factor with n are exactly n±2q. Thus a larger *physical* blind window drives ρ toward 1, which reduces the number of direct square steps rather than increasing it. More generally a composite with least factor >n^(1/3) is necessarily a semiprime (with multiplicity). For 0≤ε≤1/2 and ρ≥1−ε the step count is O(1+ε²√n); for ε=O(n^(−1/4)) it is uniformly bounded.

For the whole recorded 64-million near-balanced family q≤r≤1.01q, we have q≤8000 and d²≤q²/40000≤q/5<2q−1≤2m−1. Hence the unadjusted first step is already sufficient for **every** such product, regardless of how it was selected or whether it is in a genuine gap. Appending the comparison ceil(√n)=(q+r)/2 to the pinned packed replay reproduced all 106 and 553 counts without a miss. The 61,669,609 square itself is the case d=0. This mechanism is complementary to the [rough-factor Pareto models](https://github.com/eliottcassidy2000/abstract-structures/blob/ded2fcaad761e60de94119ad0a034341b1cbd28c/abstract-concepts/gilbreath-prime-launch-least-factor-pareto-marks.md), which price stored factors but do not charge a direct arithmetic certificate.

## How thin is the near-extremal tier?

Uniformly for 0≤ε≤1/2, the number of integers n∈[X,2X] that are composite and have q=least-factor(n)≥(1−ε)√n is
```
O( √X/log X  +  ε X/(log X)² ).
```
Only the sufficiently-large-X regime is asserted. Every such n is a semiprime, q and r both have size comparable to √X, and r−q=O(ε√X). Squares cost O(√X/log X). For each fixed positive even d=r−q in this range, the upper-bound two-prime sieve on q,q+d costs O(√X/(log X)² · ∏_(ℓ|d, ℓ>2)(1+C/ℓ)); an odd difference contributes no such pair. This is the usual [Rosser upper sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) on two linear forms, with absolute constants and negligible CRT remainder at a small fixed power of √X. The divisor expansion of the weight has bounded mean, since its local increments are O(1/ℓ) and the mean gives the additional factor 1/ℓ. Sum over all positive differences to obtain the bound, with no term when the range admits no positive difference. This is an absolute upper count on these marks for **any** selection by the fold, since a composite belongs to one actual gap. It is not an upper count on all rough labels or a frequency law for selection.

## Whole-census audit, not just the balanced family

On [the full 200,000 census](https://github.com/eliottcassidy2000/math/blob/b061504e143788ba850464833df439b4a80527a9/research/hardy_gilbreath_actual_hot_factor_blind_census_20261214.md), of the 1,177 hot labels invisible to the padded ten-rank factor bank, all 1,177 are semiprimes; 1,175 obey the sufficient least-factor cube test. Only 89 pass the very first unadjusted square test. The parity-aware bounds are:

| Square tests allowed | Factor-blind 1,177 certified | All 12,094 hot marks certified |
| ---: | ---: | ---: |
| 1 | 116 | 945 |
| 2 | 163 | 1,292 |
| 4 | 224 | 1,780 |
| 8 | 312 | 2,458 |
| 16 | 425 | 3,273 |
| 32 | 556 | 4,091 |

Thus the most extreme large-factor examples are not necessarily the most expensive direct certificates, but a cheap probe does not eliminate the whole hot population. An explicit parity-aware one-test failure is labelled 3,569=43·83 in the genuine gap after 3,559; the first compatible m=61 misses, the next m=63 proves compositeness. This remains a reduced-reserve diagnostic, not a proof about the full reserve.

## Exact dense verification (JavaScript)

The census logic is the cited replay; the additional tests compare each selected integer to the sequence of candidate squares, without using its stored factor information to choose a probe.

```js
function cert(n,parity=false){let m=Math.ceil(Math.sqrt(n));if(parity&&(m&1)!==(n%4===1?1:0))m++;
 let b=Math.floor(Math.sqrt(m*m-n));return b*b===m*m-n&&m-b>1?[m-b,m+b]:null;}
function stats(a){const z={n:a.length,basic:0,parity:0,semiprime:0,squares:0};
 for(const x of a){z.basic+=Number(!!cert(x.n));z.parity+=Number(!!cert(x.n,true));z.semiprime+=+(x.n===x.l*x.o&&x.r===x.o);z.squares+=+(x.l===x.o);}
 return z;}
function scan(N){
const M=N+4000, sp=new Uint32Array(M+1),p=[];
for(let i=2;i<=M;i++){if(!sp[i]){sp[i]=i;p.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)if(!sp[j])sp[j]=i;}}
const edge=new Uint16Array(p.length), tmp=new Uint16Array(p.length);let prev=edge,next=tmp,len=0,best=-1,rec=[],hit=0,eligible=0,rank10=0,all=[],blind=[];
for(let i=2;i+1<p.length&&p[i]<=N;i++){
const P=p[i],D=(p[i+1]-P)/2;
next[0]=(P-p[i-1])/2;let c=next[0]>1?0:-1;
for(let j=0;j<len;j++){let x=Math.abs(next[j]-prev[j]);next[j+1]=x;if(x>1)c=j+1;}
len++;[prev,next]=[next,prev];let R=0,S=0;
for(let j=0;j<=c;j++){const x=prev[j];R=Math.max(x,R-x);S+=x;}
if(R<2||D<=1)continue;
let F=a=>{for(let j=0;j<=c;j++)a=Math.abs(a-prev[j]);return a};
const h=F(D);if(h>=R)continue;eligible++;
for(let a=1;a<D;a++){
 const f=F(a);if(f<R)continue;
 hit++; const n=P+2*a,q=sp[n];if(q===n)throw Error('interior prime'); let item={n,l:q,o:n/q,r:sp[n/q],P,a};all.push(item);
 let lo=0, hi=Math.min(i-1,p.length-i-1);
 const clear=K=>p[i-K]>n-2*q&&p[i+K]+2*(D-1)<n+2*q;
 if(!clear(0))continue;
 while(lo<hi){let m=(lo+hi+1)>>1;if(clear(m))lo=m;else hi=m-1;}
 if(lo>=10){rank10++;blind.push(item);}
 if(lo>best){best=lo;rec.push({P,Q:p[i+1],a,n,q,b:n/q,R,S,h,f,K:lo,left:p[i-lo],right:p[i+lo],pad:2*(D-1),prefix:[...prev.slice(0,c+1)],neighborLeft:p[i-lo-1],neighborRight:p[i+lo+1]});}
}}
return {eligible,hit,rank10,rec,all,blind};
}
const t=scan(200000), b=t.rec.at(-1);
if(t.eligible!==11806||t.hit!==12094||t.rank10!==1177||b.K!==71||b.n!==197881)throw Error('census');

function work(n){
 let m=Math.ceil(Math.sqrt(n));if((m&1)!==(n%4===1?1:0))m++;
 for(let i=1;i<=32;i++,m+=2){let b=Math.floor(Math.sqrt(m*m-n));if(b*b===m*m-n&&m-b>1)return i;}return 33;
}
const row=t.blind.map(x=>work(x.n)),all=t.all.map(x=>work(x.n));
const table=[1,2,4,8,16,32].map(k=>[k,row.filter(j=>j<=k).length,all.filter(j=>j<=k).length]);
if(JSON.stringify(table)!=='[[1,116,945],[2,163,1292],[4,224,1780],[8,312,2458],[16,425,3273],[32,556,4091]]')throw Error('Fermat outcomes');
if(t.blind.filter(x=>x.l**3>x.n).length!==1175||stats(t.blind).semiprime!==1177||stats(t.blind).basic!==89)throw Error('sample factors');
console.log(table);

```
