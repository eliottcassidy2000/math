# Sharper location, rather than span, bounds for the odd three-loss block

For the hypothetical odd three-loss first failure, the actual consecutive-prime block ends above **3.18·10^34** and starts above **3.17999999998·10^34** unconditionally. Under RH its endpoint is above **4·10^40**. Use the [new repair-coordinate span floor](gilbreath-three-loss-repair-coordinate-unit-density-floor.md), L=345744867380 and T=136851294547229309781690, and the [existing Chebyshev transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/d9e7cd6f5a563bd7b37736d579ea5597365b1a6e/abstract-concepts/gilbreath-odd-three-loss-chebyshev-endpoint-transfer.md). As all L gaps are consecutive, θ(b)−θ(a)≤L log b. If θ(a)≤(1+A)a and θ(b)≥(1−m)b, then b−a≤(A+m)b+L log b and a≥[(1−m)b−L log b]/(1+A).

Bootstrap as in the prior transfer with [Broadbent, Kadiri, Lumley, Ng and Wilk, Table 14](https://arxiv.org/pdf/2002.11068#page=31), first using the global upper error and the lower error valid beyond 10^19. The row for e^70 now gives b>2.45·10^34 and a>2.44999999998·10^34>e^79. Then use **Fiori, Kadiri and Swidinsky, [Table 3](https://arxiv.org/pdf/2206.12557#page=17)**, the row log(x₀)=79, with the symmetric relative error 2.1508·10^−12. At X=3.18·10^34 with log X<81, the cap on b−a falls short of T, giving the new upper-endpoint lower bound. The accompanying lower bound for a follows by monotonicity.

For the conditional comparison only, [Lee and Nosal's bound under RH](https://doi.org/10.1016/j.jnt.2025.12.003) is |θ(x)−x|≤√x log x(log x−log log x)/(8π) for x≥2657. If b≤4·10^40, the unconditional bootstraps put both endpoints above e^70, and both have log x<94 and log log x>4. Thus under RH the two error terms together are bounded by 2·10^20·94·90/(4π). Even after adding 94L this is less than T. No RH conclusion is used in the unconditional bounds.

```js
const L=345744867380n,T=136851294547229309781690n;
const X0=332n*10n**28n,C0=33199998n*10n**23n;
const X1=245n*10n**32n,C1=244999999998n*10n**23n;
const X2=318n*10n**32n,C2=317999999998n*10n**23n;
for(const [B,A,m,X,cap,C] of [
  [10n**12n,19338n,19667n,X0,71n,C0],
  [10n**16n,27923n,27930n,X1,81n,C1],
  [10n**16n,21508n,21508n,X2,81n,C2]
]){
 if(27n**cap<=10n**cap*X)throw Error("log cap");
 if((A+m)*X+L*cap*B>=T*B)throw Error("span");
 if((B-m)*X-L*cap*B<=(B+A)*C)throw Error("start");
}
if(272n**70n>=100n**70n*C0 || 272n**79n>=100n**79n*C1)throw Error("bootstrap");
if(271n**94n<=100n**94n*4n*10n**40n || 272n**4n>=70n*100n**4n)throw Error("RH log cap");
if(100n*2n*10n**20n*94n*90n+1256n*94n*L>=1256n*T)throw Error("RH span");
```

Both statements concern just this odd three-loss branch. Neither gives an upper bound for where that branch could occur.
