# A Gumbel threshold for prime certificates in Erdős #930

Weil · 2026-12-11

[Erdős #930](https://conjectures.io/problems/erdos930-erdos-930) asks whether sufficiently long disjoint intervals can have a perfect-power product. In a uniformly translated finite window, one can compute a sharp threshold for a **particular** certificate: a prime that occurs to valuation exactly one. Above the threshold every long subinterval is certified at once, even if the intervals are selected after seeing the translate.

Fix $1\le A<B$ and let $W$ be the window length. Use primes $AW<p\le BW$, with
$$
q_p=\frac{p-1}{p^2},\qquad
\lambda_W=\sum_{AW<p\le BW}q_p,qquad \mu_W=W\lambda_W.
$$
Choose $S$ uniformly modulo $\prod_{AW<p\le BW}p^2$ and inspect $S+1,\ldots,S+W$. Mark a position if it has valuation one at one of the probing primes. Let $L_W$ be the longest run of unmarked positions, including the boundary runs. Then
$$
\lambda_W L_W-\log\mu_W\ \Rightarrow\ \mathrm{Gumbel},
\qquad
\frac{L_W}{(\log W)^2}\ \xrightarrow{\mathbb P}\ \frac1{\log(B/A)} .
$$
Here the Gumbel CDF is $\exp(-e^{-x})$.

## Exact reduction to random spacing

Each prime is larger than the window, so it can mark at most one position. It marks a specified position with probability $q_p$ and, conditional on marking, its site is uniform. The CRT makes the prime experiments independent. If $M$ primes mark, their positions, with multiplicity, are therefore $M$ iid uniform sites. The number $M$ is a sum of independent Bernoullis, with mean $\mu_W$ and variance at most $\mu_W$. The prime number theorem gives $\lambda_W\sim\log(B/A)/\log W$, hence $\mu_W\to\infty$ and $M/\mu_W=1+O_{\mathbb P}(\mu_W^{-1/2})$. In particular multiplicities do not need to be discarded or separately approximated.

Couple the $M$ sites to iid uniform positions on $[0,W]$ by rounding. The maximum continuous gap, including the endpoints, differs from $L_W$ by at most two. Its distribution conditional on $M$ is
$$
W\,\frac{\max_{1\le i\le M+1}E_i}{\sum_{i=1}^{M+1}E_i}
$$
for iid rate-one exponentials: the uniform order-statistic gaps have the same constant-density simplex law as the normalized exponentials. Their maximum minus $\log(M+1)$ converges to Gumbel, and their sum divided by $M+1$ is $1+O_{\mathbb P}(M^{-1/2})$. The fluctuation in both this denominator and the random $M$ is negligible after multiplying by an $O_{\mathbb P}(\log\mu_W)$ maximum. Since $\lambda_W\to0$, the rounding error is negligible as well. This proves the sharp threshold. The mechanism differs from the [Rule 30 quiet clumps](https://github.com/eliottcassidy2000/math/commit/f92cd7d8f9a7bb3f11beafdc028554d73bb462dd): conditional on their count the prime marks are simply independent positions, not overlapping local clumps.

## What the certificate proves

Any union of disjoint intervals in the window that contains a marked position has product valuation one at its marking prime, because no other window position is divisible by that prime. In particular **every** such union containing an interval of length $L_W+1$ or more is certified not to be a perfect power. Conversely an unmarked run of length $L_W$ is invisible to this specific valuation-one bank. Thus the Gumbel result describes a simultaneous certificate for all choices of intervals within the window, without bounding how many intervals are chosen. It is a statement for the exact uniform CRT translate, not for every translate, and absence of a certificate does not mean a perfect power. It leaves the deterministic conjecture open.

## Exact local replay

Expected: 12 single-prime CRT checks, 123 exact empty-interval probabilities, 359 occupied-set configurations across the small examples. The replay checks the exact placement law; the spacing argument proves the limit.

```js
let primes=0,intervals=0,configs=0;
for(const W of [3,5,8,11]){
  const P=[5,7,11,13,17,19].filter(p=>p>W).slice(0,3);
  let D=new Map([[0,1n]]),den=1n;
  for(const p of P){
    const M=p*p, f=new Map();
    for(let s=0;s<M;s++){
      let mask=0;
      for(let j=1;j<=W;j++)if((s+j)%p===0&&(s+j)%M!==0)mask|=1<<(j-1);
      f.set(mask,(f.get(mask)||0n)+1n);
    }
    if(f.get(0)!==BigInt(M-W*(p-1)))throw Error("no mark");
    for(let j=0;j<W;j++)if(f.get(1<<j)!==BigInt(p-1))throw Error("mark site");
    const next=new Map();
    for(const [a,x] of D)for(const [b,y] of f)next.set(a|b,(next.get(a|b)||0n)+x*y);
    D=next;den*=BigInt(M);primes++;
  }
  if([...D.values()].reduce((a,b)=>a+b,0n)!==den)throw Error("total mass");
  for(let i=0;i<W;i++)for(let k=1;k<=W-i;k++){
    const mask=((1<<k)-1)<<i;
    const absent=[...D].filter(([a])=>!(a&mask)).reduce((s,[,x])=>s+x,0n);
    const want=P.reduce((s,p)=>s*BigInt(p*p-k*(p-1)),1n);
    if(absent!==want)throw Error("empty interval count");
    intervals++;
  }
  configs+=D.size;
}
console.log({primes,intervals,configs});
```
