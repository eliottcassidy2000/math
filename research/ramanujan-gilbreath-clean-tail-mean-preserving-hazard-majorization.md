# Equal-mean clean CRT tails: hazard majorization and sharp clearance bounds

The [collision-free cutover](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) makes the number of unresolved sites a pure-death chain. The [Poisson–binomial factorization](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) and [cost-order calculation](https://github.com/eliottcassidy2000/math/blob/40082ee86e8239284e97dd5c2ea075c77b50abbe/research/gilbreath-clean-crt-tail-poisson-binomial-and-cost-order.md) answer different questions. Here we compare distinct banks with identical mean, not orderings of the same bank.

## Exact comparison

Start with m≥2 live sites. A round with rate p in [0,1/m] deletes one of j live sites with probability jp, otherwise none. An actual clean prime has p=1/(number of legal residues); comparison banks below may have arbitrary real rates in this interval. Put h=−log(1−p), H=sum h, c=−log(1−1/m). The final mean is m exp(−H).

**If the hazard vector h majorizes the hazard vector h', the final count under h is smaller in convex order than under h'.** Pad with zero rounds if necessary. More even log-hazard raises both extreme probabilities, including complete clearance, not necessarily the CDF at every cutoff.

Proof: round operators commute, since each is I+pL for the same L given by Lf(j)=j(f(j−1)−f(j)). Thus do all common rounds first and compare only the last pair, starting at any j. If their rates are a,b and (1−a)(1−b) is fixed, let Δ be the increase in ab. The probabilities of ending at j−2,j−1,j change by exactly j(j−1)Δ times (1,−2,1). For j<2 the distributions simply coincide. Balancing two log-hazards increases ab: at fixed product xy, where x=1−a,y=1−b, it lowers x+y and increases 1−(x+y)+xy. Convexity then gives the result for a single balancing; the standard pair-transfer characterization of majorization finishes the proof. The identity applies also after a common *random* pre-tail count bounded by m, by conditioning. It does not imply that such a mixture is Poisson–binomial.

## Sharp relaxed bounds, and why means can miss a zero

Among n rounds at total H≤nc, the all-equal log-hazard bank maximizes every convex score. The bank of floor(H/c) cap rounds, one remainder if nonzero, and zero padding minimizes every convex score, since its sorted partial sums are min(kc,H). In particular these are sharp upper/lower bounds for clearance. The packed bank can clear all m sites iff H>(m−1)c: the number of positive rounds must be at least m, and a prescribed sequence of m deletions then has positive probability. This is sharp for the relaxed class only, not for prime denominators.

Splitting a round into two equal log-hazards (compare with appending a zero first) always increases convex scores. In the equal n-round upper bound as n→∞ the law tends to Binomial(m, exp(−H)): the j-site survival moment is (1−j(1−exp(−H/n)))^n→exp(−jH), and finitely many such moments determine the count. This is another route to the equal-parameter independent-site upper bound, with a sharper n-round bound between the exact bank and the limit.

For the original example m=40 and 335<q≤4001 there are 484 rounds. All eleven endpoint residues are distinct for these primes. The exact count recursion gives the following comparisons at the same mean, about 28.04732538:

| Bank | P(clear) |
|---|---:|
| Packed 14 cap rounds plus one remainder | 0 |
| Actual primes | 1.55312771495e−22 |
| 484 equal log-hazard rounds | 3.25521459776e−22 |
| Independent-site limit | 1.03801643748e−21 |

### Replay (JavaScript)

```js
const m=40;
const p=[];
for(let q=337;q<=4001;q+=2){
  let prime=true;
  for(let d=3;d*d<=q;d+=2) if(q%d===0){prime=false;break;}
  if(prime)p.push(1/(q-11));
}
const H=p.reduce((s,x)=>s-Math.log1p(-x),0);
const c=-Math.log1p(-1/m), k=Math.floor(H/c);
function clear(rates){
  let D=Array(m+1).fill(0);D[m]=1;
  for(const a of rates)
    D=D.map((v,j)=>v*(1-j*a)+(D[j+1]??0)*(j+1)*a);
  return D[0];
}
console.log(p.length,m*Math.exp(-H),clear(p),
  clear(p.map(()=>-Math.expm1(-H/p.length))),
  clear([...Array(k).fill(1/m),-Math.expm1(-(H-k*c))]),
  (-Math.expm1(-H))**m);
```

## Transfer boundary and next test

The [October finite-strip archive](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8) obtains a negative-binomial time bound by extracting separated binary forcing bits; its deterministic step exploits maximum rigidity from [Chase–Hunter–Tao, Lemma 3.8](https://arxiv.org/pdf/2607.08712). That argument tracks height in a difference triangle; here the state tracks unresolved *addresses*. The reusable move is exact compression before any independent approximation. The two-pair exchange would fail for a generic colliding residue bucket (one prime can erase several sites) and does not establish that the actual consecutive-prime input supplies separated binary bits or any uniform height envelope. Next test: identify a residue-partition quotient on the exceptional prefix that preserves the conditional count distribution, then apply the sharp clean-tail bound to each quotient state.
