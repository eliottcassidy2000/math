# Compress the real-stride prime offset palette before freezing the carry

The [real-stride carry bound](https://github.com/eliottcassidy2000/math/blob/a78fabfdaa0dea06c0b41a72edc7d258a9dc3591/research/gilbreath-prime-hot-runs-real-slope-phase-and-carry-bound.md) gives O((log X)^(2K)) for K named cumulative offsets. The wheel can filter the palette **before** the floor carry is frozen. This works for arbitrary fixed offset sets, with the parity split as a special case, and improves the exponent for broad intervals of offsets.

Let increasing prime checkpoints in [X,2X] satisfy
```
p_j = floor(beta+j alpha) + e_j,     e_j ∈ E,   1≤alpha≤X^C,
```
with E a fixed finite nonempty set. For any fixed positive wheel W, set
```
D_W(E) = {u ∈ E + {0,…,W−1} : gcd(u,W)=1}.
```
Then the number of checkpoints is O_(W,E,C)((log X)^(2 |D_W(E)|)), whenever D_W(E) is nonempty. If it is empty no checkpoints are possible once X exceeds W. One can minimize over W and integer translations of E (compensated by moving beta). No improvement is claimed for all E.

**Proof.** Put t_j=(beta+j alpha)/W. Then floor(beta+j alpha)=W floor(t_j)+r_j, where 0≤r_j<W. Because each p_j is a prime greater than W, u_j=r_j+e_j must be coprime to W. We thus have exactly p_j=W floor(t_j)+u_j with u_j in the fixed filtered palette. Use Dirichlet and freeze the carry for the floor at slope alpha/W. A fixed fraction of the square-root-size sampled subsequence is an integer progression of stride a in its floor, with a≥1 once the Dirichlet accuracy is tighter than 1/W. In the actual prime coordinates its stride is Wa and its palette is D_W(E). Now apply the [finite offset CRT cover](https://github.com/eliottcassidy2000/abstract-structures/blob/845571d1ce0f1f595ab571f5bc63f105150e18b1/concepts/guarded-computation/gilbreath-finite-offset-prime-boundary-crt-cover.md), using distinct primes not dividing Wa. The product bound gives the stated exponent. The mark r_j can vary freely; we have not assumed it is periodic or kept a separate subsequence for each r_j.

**Examples.**
- Two consecutive offsets can be translated to E={0,1}, where W=2 gives D={1}. Thus the model is exactly a single odd-floor rail p_j=2 floor((beta+j alpha)/2)+1. The quadratic-log upper bound agrees with the independent [opposite-parity improvement](https://github.com/eliottcassidy2000/math/blob/09501b00cf9d6a782b38249299b75d83c15b7b24/research/gilbreath-beatty-prime-bound-parity-split-real-stride.md); unlike one offset in the original floor model, it does not force an integer stride. For beta=418 and alpha=61/2 the eight checkpoints are 419,449,479,509,541,571,601,631, and both offsets occur.
- An interval of 30 offsets can use W=6 with |D|=11, improving the exponent 60 to 22. An interval of 100 offsets can use W=30 with a translation by 2 and |D|=33, improving 200 to 66.
- For an interval of K offsets take W the primorial up to (log K)/4. Then W=K^(1/4+o(1)) and |D|≤(K/W+2) phi(W). The [Mertens product formula](https://doi.org/10.1515/crll.1874.78.46) shows that |D|≤(exp(−gamma)+o(1)) K/log log K as K→∞. This compares exponents for individually fixed K; it is not a uniform growing-K bound in X.

For a fixed Pascal depth, multiply the checkpoint bound by the fixed number of gaps per block and add the unfinished fringe. The method still needs bounded **cumulative** offsets at the actual checkpoint primes. It does not prove such a bound from binary periodicity, per-gap noise, or the prime-2 wall.

## Replay
```js
const N=1000000,f=new Uint8Array(N+1);f[0]=f[1]=1;
for(let p=2;p*p<=N;p++)if(!f[p])for(let j=p*p;j<=N;j+=p)f[j]=1;
let best={R:0};
for(let A=5;A<=81;A+=2)for(let B=3;B<10000;B++){
 let p=[],e=[];
 for(let j=0;;j++){
  const t=Math.floor((2*B+j*A)/2), v=t+(t%2===0?1:0);
  if(v>N||f[v])break;
  p.push(v);e.push(v-t);
 }
 if(p.length>best.R&&new Set(e).size===2)best={R:p.length,A,B,p,e};
}
console.log(best);
for(let K of [2,30,100,1000]){
 let b=[K,1,0]; const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let W of [2,6,30,210,2310])for(let s=0;s<W;s++){
  let n=0;for(let x=s;x<s+K+W-1;x++)if(gcd(x,W)===1)n++;
  if(n<b[0])b=[n,W,s];
 }
 console.log(K,b);
}
```
