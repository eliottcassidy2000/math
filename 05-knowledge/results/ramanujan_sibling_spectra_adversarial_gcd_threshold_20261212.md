# Error-correcting the forced divisor in sibling tournament spectra

[The shared-core gluing law](https://github.com/eliottcassidy2000/math/commit/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e) gives sibling half-polynomials H_i=g F_i, where the hidden physical overlap fixes g and independent uniform stars give independent uniform monic F_i of degree d≥1 over F_q (q even). The usual gcd is fragile when some reports can be replaced. Here the choice of which reports to replace may depend on *all r true siblings*. We analyze one blind decoder: it sees the reported polynomials, not the stars or the hidden core. This is not an impossibility threshold for decoders with extra side information.

## Exact adversarial criterion

For 0≤e<r/2, take the lcm of the gcds of all (r−e)-subsets of reports. Equivalently, retain the largest power of each irreducible supported by at least r−e reports. Let t=r−2e. The decoder returns g for every choice of up to e replacements **if and only if** no irreducible divides t or more of the original F_i.

Indeed each exact power in g always has at least r−e honest supports. Any one excess power above g would need at least t honest supports, so a successful attack implies t original residual supports. Conversely, take t original indices supporting an offending irreducible, replace e reports outside those indices by same-degree multiples of g times that irreducible, and obtain r−e supports. There are 2e eligible indices outside the witnesses. Valid same-degree replacements exist since the residual degree is d. This also proves that r−e is the best universally non-erasing support threshold: above it e replacements can erase a genuine factor with exactly r−e supports. At t=1 recovery by this rule is impossible for d≥1. For e=0 it reduces to the ordinary common gcd.

If corrupt positions were fixed independently before sampling, the same test is on r−e honest originals instead of all r. That distinction is substantial, even with one error.

## Probability, finite and limiting

For t≥2 the worst-case success probability as d→∞ is the positive product

    L(q,r,t) = ∏_(f monic irreducible) P{Bin(r,q^(−deg f)) < t}.

There is also an exact finite formula. Assign each irreducible f either an empty subset of the r labels with weight 1, or a subset J of size j≥t with weight (−1)^(j−t+1) binom(j−1,t−1). Sum the products of weights times q^(−Σ_f |J_f| deg f), but keep only assignments with per-label load Σ_(f:i in J_f) deg f≤d. A single local indicator expands in the squarefree divisibility bits this way by Boolean Möbius inversion. On averaging, a specified product of distinct irreducibles divides a uniform degree-d polynomial with probability q^(−load) up to d, and probability 0 beyond d. This proves the formula without assuming independence across prime tests at finite d.

The difference from L is O_(q,r,t,θ)(q^(−θd)) for any 0<θ<t−1. To bound omitted terms, charge to one overloaded label i and majorize the signed terms in absolute value with an extra factor q^(θ load_i). The absolute local weighted sum is 1+O_(r,t)(q^(−(t−θ)deg f)); its Euler product converges since t−θ>1. Remove the factor q^(θd) and sum over the r choices of i. This adapts the union-of-support prime expansion in [Arias de Reyna–Heyman, equation (1.1) and Theorem 1.1](https://arxiv.org/pdf/1706.01181): their forbidden sets are pairs in a graph and the degree box is bounded above; here the hyperedges are all t-subsets, coefficients have exact degree, and the decoder supplies the hypergraph.

Over F₂ with one adaptive replacement, the fixed-r large-d success probabilities for r=4,5,6,7,8 are approximately 0.054062, 0.215071, 0.411723, 0.589860, 0.728606. In particular four reports are not remotely a 7/8 guarantee against one replacement: 7/8 was the error-free probability. The product tail after irreducible degree L is bounded in absolute error by binom(r,t) q^(−(t−1)(L+1))/(1−q^(1−t)), by summing local failure bounds.

## Sharp many-sibling transition for this decoder

For fixed q and d≥2 (or varying d≥2), the probability tends to one or zero when e/r stays strictly below or above (1−1/q)/2, respectively. At t=r/q+s√r+o(√r), for fixed real s, it tends to

    Φ(s / √((1/q)(1−1/q)))^q,

where Φ is the standard normal CDF. Thus over F₂ precisely at quarter corruption (up to o(√r) rounding) the probability tends to 1/4, not 1/2.

For proof, the q linear-factor indicators on a single monic polynomial have means 1/q and are pairwise independent, by division by two distinct linear factors, since d≥2. The vectors from separate reports are independent with a bounded norm and fixed diagonal covariance; the multivariate CLT also applies along varying d. Therefore their normalized support counts converge jointly to independent Gaussians. Higher degree factors cannot matter in the transition: for each degree at least 2 and up to any fixed cutoff, apply the binomial Chernoff bound since q^(−2)<1/q. Beyond a sufficiently large cutoff K the union bound is ≤2^r Σ_(k>K) q^(−(t−1)k), exponentially small in r when t/r is bounded away from zero. The same estimates give success below the corruption threshold; above it one linear factor suffices for failure with probability tending to one. At d=1 the linear-factor covariance is different (the q counts are multinomial), so the stated boundary law is not asserted.

## Archive and dictionary

The [September mandatory-wedge pass](https://github.com/eliottcassidy2000/math/commit/591367f9208f9f96b0f9be997124a0e7e5e08108) runs literal overlap tests before removing candidate clocks. The transferable idea is to keep which labels jointly support a bad pattern: the relevant witness here is a t-set, not an average count or a selected honest set. Its lonely-runner conclusion does not transfer. The concrete dictionary is sibling tournament charts with a fixed labeled overlap ↔ independent monic residuals above a forced divisor; erasing chart identity still preserves per-prime support, but moving from siblings to successive growth loses the independent-residual model. Neither the full hidden matrix nor unmarked tournament isomorphism is recovered. A next test is whether the physical valid-star constraints or known probe labels improve the corruption budget.

## Replay

Exact finite enumeration and the load formula agree on the cases below; the first two also try all 16,896 possible one-report replacements (same-degree polynomials) across their entire tuple census. In degree 3 the successful counts for r=4,5,6 are 72, 6600, 107900 respectively. The limiting numbers are calculated separately with the product and geometric tail bound.

```js
const deg=x=>31-Math.clz32(x);
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a}
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1}return z}
function div(a,b){let z=0;while(a&&deg(a)>=deg(b)){const k=deg(a)-deg(b);z^=1<<k;a^=b<<k}if(a)throw Error("division");return z}
const bin=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a};
function primes(d){
 let I=[];
 for(let b=2;b<(2<<d);b++)if(!I.some(p=>deg(p)*2<=deg(b)&&rem(b,p)===0))I.push(b);
 return I;
}
function main(r,e,d,attack){
 const t=r-2*e,I=primes(d),m=1<<d,V=Array.from({length:m},(_,i)=>i+m);
 let finite=0,checks=0;
 function expansion(i,loads,weight){
  if(i===I.length){finite+=weight*2**(r*d-loads.reduce((a,b)=>a+b,0));return}
  expansion(i+1,loads,weight);
  const k=deg(I[i]);
  for(let mask=1;mask<(1<<r);mask++){
   let y=loads.slice(),j=0;
   for(let a=0;a<r;a++)if((mask>>a)&1){y[a]+=k;j++}
   if(j>=t&&y.every(a=>a<=d))expansion(i+1,y,weight*((j-t)%2?1:-1)*bin(j-1,t-1));
  }
 }
 expansion(0,Array(r).fill(0),1);
 let good=0;
 function visit(A){
  if(A.length<r){for(const x of V)visit(A.concat(x));return}
  let expected=I.every(p=>A.filter(x=>!rem(x,p)).length<t);
  if(expected)good++;
  if(!attack)return;
  const g=4,H=A.map(x=>mul(g,x)); let ok=true;
  for(let k=0;k<r;k++)for(let repl=4*m;repl<8*m;repl++){
   const v=H.slice();v[k]=repl;let h=1;
   for(let skip=0;skip<r;skip++){
    const j=v.reduce((s,p,i)=>i===skip?s:gcd(s,p),0);
    h=mul(h,div(j,gcd(h,j)));
   }
   if(h!==g)ok=false;
   checks++;
  }
  if(ok!==expected)throw Error("corruption test");
 }
 visit([]);
 if(finite!==good)throw Error("count");
 return {r,e,d,good,total:m**r,attacks:checks};
}
function limit(r,e,L=64){
 const t=r-2*e, n=Array(L+1).fill(0n);
 for(let k=1;k<=L;k++){
  let s=2n**BigInt(k);for(let j=1;j<k;j++)if(k%j===0)s-=BigInt(j)*n[j];
  n[k]=s/BigInt(k);
 }
 let logs=0;
 for(let k=1;k<=L;k++){
  let u=2**(-k),b=0;
  for(let j=t;j<=r;j++)b+=bin(r,j)*u**j*(1-u)**(r-j);
  logs+=Number(n[k])*Math.log1p(-b);
 }
 return Math.exp(logs);
}
console.log([main(4,1,1,true), main(4,1,2,true), main(4,1,3,false),
             main(5,1,3,false), main(6,1,3,false)]);
console.log([4,5,6,7,8].map(r=>limit(r,1)));
```
