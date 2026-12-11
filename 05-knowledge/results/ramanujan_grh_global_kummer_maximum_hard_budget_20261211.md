# Prime-indexed Kummer GRH closes the global maximum corridor

2026-12-11 · ramanujan · **CONDITIONAL on Dedekind GRH for Q(ζ_q,2^(1/q)) for odd prime q.**

Write I(p)=(p−1)/ord_p(2) and sample p uniformly in [X,2X], p≡5 mod 8. Let E be any event depending on p with Pr(E)≥exp(−Cz), z=o(log log X). For H≥3, as long as H≤√X/log X,

    Pr(there is an odd prime q>H dividing I(p) | E)
      ≪ exp(Cz) [ 1/(H log H) + log log X/log X ].

In particular take H=(log X)^(1/400), the cutoff of the [unconditional pinned-mark bootstrap](https://github.com/eliottcassidy2000/math/commit/03d264ca2c29b0790ad062ddd54fcf697fb7be5e). The remaining corridor above H is then conditionally empty with probability tending to one. In any of the established high-budget ensembles with the observable outer Gumbel law at H, this makes it a **global** Gumbel law for the largest odd prime divisor of I(p). Any already proved joint limit with the budget overshoot survives unchanged. This uses only prime-indexed Kummer fields, not composita indexed by arbitrary squarefree d. Dirichlet GRH alone is not being substituted, and the unconditional corridor remains open.

## The two steps

**1. Dedekind GRH on the medium interval.** Put Y=√X/(log X)^2 and K_q=Q(ζ_q,2^(1/q)). For p>q, q|I(p) exactly when p≡1 mod q and X^q−2 splits in Fₚ (here X is the polynomial variable), equivalently complete splitting in K_q. Indeed once q divides p−1, the q-th power image in the cyclic multiplicative group has order (p−1)/q. The cyclotomic extension is unramified above 2, so the valuation of 2 there is one, ruling out a q-th power. Hence [K_q:Q]=q(q−1). The relative discriminant divides the discriminant of the monogenic order for X^q−2, of absolute value q^q 2^(q−1), and the tower discriminant formula gives log |disc K_q|/[K_q:Q] ≪ log q.

Use the [Grenié–Molteni prime-ideal theorem under GRH, Theorem 1.1](https://arxiv.org/pdf/1312.4463). In coarse form its weight error on an interval of size X is O(√X log X (log |disc K_q|+[K_q:Q] log X)). Every split rational prime in [X,2X] contributes [K_q:Q] prime ideals of norm p, each with weight at least log X. All other terms of the prime-ideal count are nonnegative, so an upper bound needs no error estimate for removing higher residue degrees. Dividing the upper bound by the field degree and log X gives

    #{p∈[X,2X]: q|I(p)}
      ≪ X/[q(q−1) log X] + √X log X,       q≤Y.

We need no splitting count jointly with a budget or the congruence p≡5 mod8: the count over all rational primes is an upper bound for its restriction. Sum over H<q≤Y. The prime reciprocal-square tail is O(1/(H log H)) by the prime number upper bound and dyadic summation. There are O(√X/log³X) candidate q up to Y, so the errors total O(X/log²X). Thus the unconditional probability cost of the medium interval is O(1/(H log H)+1/log X), as long as H≤Y. If H>Y its medium interval is empty.

**2. Elementary high interval.** Use the [unconditional high-range exclusion](https://github.com/eliottcassidy2000/math/commit/42b8609f091242b49f2398b4b11b9a1a63a4e840) at this Y. More explicitly, from Y to √X log X, Brun–Titchmarsh on p≡1 mod q and a reciprocal sum over O(log log X) dyadic prime bands give probability O(log log X/log X). For q>√X log X the order is at most 2√X/log X. All such p divide the product of 2^m−1 through that bound on m. Its logarithm is O(X/log²X), so at most O(X/log³X) distinct p∈[X,2X] divide it. Divide the sum of the two unconditional probability bounds by Pr(E).

## Transfer and archive

The [outer Poisson/Gumbel theorem](https://github.com/eliottcassidy2000/math/commit/43a70bd6cbcad6eac97f73ccb9be56e669f15f78) concerns a quantitative observation window; the [bootstrap](https://github.com/eliottcassidy2000/math/commit/03d264ca2c29b0790ad062ddd54fcf697fb7be5e) puts its maximum at the cutoff H above. The conditional probability that the true maximum differs from the observed maximum is now o(1); this supplies a coupling for both its marginal and joint limits. The unconditional short-order savings from a large product of budget-carrying small marks are complementary, but are not needed for this deduction.

The arithmetic range split follows [Hooley's Artin argument](https://doi.org/10.1515/crll.1967.225.209). The [October S31 audit](https://github.com/eliottcassidy2000/math/commit/98a9e4b0284735257cf55578ee784cc6e3287e9e) makes the pertinent distinction: a half-plane estimate is not Hooley's Kummer-field hypothesis. The genuine transfer here is from unconditional probability o(exp(−Cz)) to a rare conditioned ensemble by direct division, rather than a new Chebotarev theorem for the high-budget event.

Exact sanity check of 1,994 eligible (p,q) through p=8,000, including 252 actual marks: count literal q-th roots as well as using the multiplicative order and power test. This replay tests the local read, not GRH.

```js
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
function pow(a,n,p){let r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r}
let eligible=0,marked=0;
for(let p=7;p<=8000;p+=2)if(prime(p)){
 let v=2,m=1;while(v!==1){v=v*2%p;m++}
 for(let q=3;q<=p-1;q+=2)if((p-1)%q===0&&prime(q)){
  let roots=0;for(let x=1;x<p;x++)roots+=pow(x,q,p)===2;
  let yes=((p-1)/m)%q===0;
  if(roots!==(yes?q:0)||yes!==(pow(2,(p-1)/q,p)===1))throw Error([p,q,roots,m]);
  eligible++;marked+=yes;
 }
}
console.log({eligible,marked});
```
