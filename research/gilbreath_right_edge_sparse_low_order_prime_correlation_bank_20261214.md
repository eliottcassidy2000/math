# A sparse terminal bank trades tail length for bounded-order prime correlations

The [folded Lucas block](https://github.com/eliottcassidy2000/math/blob/2a132c93b23f8264d41bc6c18ca65ef9ed81f59d/research/gilbreath_right_edge_cap_lucas_folded_prime_sign_second_moment_20261214.md) identifies a moving-block second moment, but a block of polylogarithmic width can require correlations involving n/polylog(n) distinct prime labels. One can keep the correlation order **fixed** and still have a bank large enough to fund a Cramér-scale cap, by leaving a longer suffix for the separate per-driver checks.

For prefix index n let s=floor(log₂ n), fix a positive integer d<s, take L=2^(s−d), and use the last complete L-block of order indices strictly below n. Write n=(h+1)L+r, 0≤r<L. For low address u the driver parity is the XOR of b_(n−qL−v) over q submask of h and v submask of u, where b_j=(p_j−1)/2 mod 2 for the odd primes. Keep only addresses of popcount at most a. The bank size is

    H = Σ_(j=0)^a binom(s−d,j)

with a fixed. Let W be the number of odd half-drivers in the bank and let Z=H−2W. The bank pays 2W in full gap units. If G≤2+2W, it funds a trial gap G and every driver *before the bank block* bounded by G. The last <2L drivers still require their own suffix checks. Their number is at most 2^(1−d)n, not polylogarithmic.

## Fixed-order statistical target

For two distinct retained addresses u,v, the pair character has exactly

    2^popcount(h) · (2^popcount(u)+2^popcount(v)−2·2^popcount(u&v))

different prime labels. Since h≤2^(d+1)−2, it has at most d one bits. Therefore the pair character uses at most **2^d(2^(a+1)−2)** distinct labels. The orders are bounded for all n once (d,a) is fixed. The offsets still grow and vary; this is not a claim that classical results on fixed short consecutive residue words estimate such correlations. In particular, a=2 and d=2 use at most 24 labels per pair character; a=3 and d=2 use at most 56.

On each dyadic n-range the size H is constant. If the mean signed pair product over endpoints and distinct bank pairs is o(1), then E Z²=o(H²). It follows by the second-moment inequality that for any fixed δ>0, 2+2W≥(1−δ)H+2 on a density-one subset of that range. Under fair input bits the characters are distinct and orthogonal, so E Z²=H; this is only a calibration, not a model assumption in the reduction. For a=2, H∼(log n)²/(2(log 2)²), and log p_n∼log n. Thus a fixed cap c log² p_n with c<1/(2(log 2)²), in particular c=1, can be funded on density one **if** this bounded-order mean cancellation is established. For a=3 any fixed c fits asymptotically under the same kind of estimate. A separate bound on earlier heights and the actual next gap is still necessary, and final-tail checks remain separate. Increasing d shortens the unchecked fraction but raises the required character order.

## Actual-prime comparison

For 4,096≤n≤16,384, the cubic bank with d=2 has 176–299 drivers per endpoint. It funds the historical gap maximum at all 12,289 endpoints and the even floor of log² p at 12,288, missing only at p=71,233 (budget 122; target 124). Its mean squared sign sum is 214.9507, versus mean bank size 213.3395 (the fair-bit baseline). The quadratic bank in this same small range funds *none* of those log² p caps. Its asymptotic size comparison cannot be used as a finite estimate, in part because log p_n is substantially larger than log n here.

```js
const N=16384,T=4096,S=new Uint8Array(195000),p=[];
for(let i=2;p.length<=N;i++)if(!S[i]){
 p.push(i);if(i*i<S.length)for(let j=i*i;j<S.length;j+=i)S[j]=1;
}
const b=p.map(x=>((x-1)>>1)&1);let historical=0,record=0,bad=[],mean=0,sumM=0,quad=0;
const pop=n=>n?1+pop(n&(n-1)):0;
for(let n=2;n<=N;n++){
 record=Math.max(record,p[n]-p[n-1]);if(n<T)continue;
 const s=31-Math.clz32(n),L=1<<(s-2),h=Math.floor(n/L)-1,B=new Uint8Array(L);
 for(let i=0;i<L;i++){let j=h,c=0;for(;;j=(j-1)&h){c^=b[n-L*j-i];if(!j)break;}B[i]=c;}
 let W=0,M=0,W2=0;
 for(let u=0;u<L;u++){const k=pop(u);if(k>3)continue;
  let x=u,c=0;for(;;x=(x-1)&u){c^=B[x];if(!x)break;}M++;W+=c;if(k<=2)W2+=c;
 }
 const g=2+2*W,goal=2*Math.floor(Math.log(p[n])**2/2);
 if(g>=record)historical++;if(g<goal)bad.push([n,p[n],g,goal]);if(2+2*W2>=goal)quad++;
 mean+=(M-2*W)**2;sumM+=M;
}
if(bad.join()!=="7050,71233,122,124"||historical!==12289||quad||
 mean!==2641529||sumM!==2621739)throw Error("census");
```

The [permanent-panel lower bounds](https://github.com/eliottcassidy2000/math/blob/fbc78f9445071f977262174154d8f7fdccb0c4fc/research/hardy_gilbreath_reverse_pascal_mass_multiscale_prime_panels_logstar_20261214.md) are unconditional and answer a different question. The sparse bank trades the length of the unchecked tail for a reduced correlation order; it does not yet prove prime cancellation, the desired Cramér bound, or a uniform terminal height.
