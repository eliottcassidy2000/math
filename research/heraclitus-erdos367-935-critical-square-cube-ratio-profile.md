# Exact breakpoints in the square-to-cube crossover (Erdős 367/935)

Use P=∏ B₂(n+i), V=∏ B₃(n+i) and A=P/V, the exact-square register. The concurrent [Riemann crossover](https://github.com/eliottcassidy2000/math/blob/1a950b752694f34610cee0dab7b037bbc303720b/research/riemann-erdos367-935-square-cube-critical-crossover.md) and [Shannon uniform-threshold result](https://github.com/eliottcassidy2000/math/blob/eb5689cf389b580b201dd34e585e7d856b91019f/research/erdos367-935-simultaneous-square-cubic-moving-tail.md) give the base profile for the density ratio as T/U→c and U→∞:

    F(c) = E_*[min(1,(A/c)^(2/3))].

The star law tilts each p-adic address by V_p^(2/3). This note determines **every breakpoint for triples** and certifies the first segment numerically.

For three consecutive starts p²>3 at every prime, so at most one site has valuation two or higher. The star-law coordinate A_p is therefore either 1 or p². Its probability of being p² is
     
    w_p = 3(1−1/p)p^(-2) / Z_p,
    Z_p = 1 − 3/p³ + 3(1−1/p) / [p(1−p^(-1/3))].

The expression for Z_p is the tilted sum of the disjoint v≥3 contributions and their complement. These coordinates are independent and Σ_p w_p<∞. Each w_p is strictly between zero and one, so the support of A is **exactly the squares of squarefree positive integers**, including 1. More explicitly for squarefree m,

    Pr_*(A=m²) = π₀ ∏_(p|m) w_p/(1−w_p),     π₀=∏_p(1−w_p).

Away from this discrete support the profile is smooth. At c=a in the support, the right derivative minus the left derivative is −2 Pr_*(A=a)/(3a): differentiate each term on its smooth side, noting that only the term A=a changes from a constant to a power at c=a. Hence **every** supported value is a first-derivative breakpoint and no other value is. For 1<c<4 the entire answer reduces to

    F(c)=1−π₀(1−c^(−2/3)),      0.73118926 < π₀ < 0.73121120.

Thus the first nontrivial transition depends on a roughly 73.12% atom at A=1. The arithmetic breakpoint 4 is not a continuum approximation.

## Certified product interval

For p≤100,000, bracket p^(-1/3) between consecutive integer multiples of 10^(-15), checking cubes exactly; survival 1−w_p increases with that input. Multiply with outward-rounded fixed-point arithmetic. Since Z_p≥1, w_p≤3/p²; the omitted product is at least 1−3/P by the sum over all integers beyond P. The code prints the scaled lower and upper bounds.

```js
const P=100000, S=10n**15n, S3=S**3n, comp=new Uint8Array(P+1); let L=S,H=S;
for(let p=2;p<=P;p++)if(!comp[p]){
  for(let m=p*p;m<=P;m+=p)comp[m]=1;
  const b=BigInt(p),b3=b**3n;
  let lo=0n,hi=S;
  while(hi-lo>1n){const m=(lo+hi)/2n;if(b*m**3n<=S3)lo=m;else hi=m;}
  function survival(j){const a=3n*(b-1n)*(S-j),d=(b3-3n)*(S-j)+3n*(b-1n)*b*S;return [d-a,d];}
  const [l,ld]=survival(lo),[h,hd]=survival(hi);
  L=L*l/ld;H=(H*h+hd-1n)/hd;
}
L=L*BigInt(P-3)/BigInt(P);
console.log([L.toString(),H.toString(),S.toString()]);
```

This is a refinement of the conditional density profile for triples, not a pointwise upper bound for #367 or #935.
