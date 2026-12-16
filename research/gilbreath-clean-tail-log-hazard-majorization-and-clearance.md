# Exact convex order for collision-free CRT tails with the same mean

The [count-only wheel](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) and [Poisson-binomial factorization](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) give complementary descriptions of a collision-free tail. Here is a comparison of two such tails before finding any roots: at fixed survival mean, spreading the hazard more evenly over the primes increases the final count in convex order. In particular it increases the chance of complete clearance. The rule also applies after mixing over a marked collision prefix.

A step with legal-residue count a gives per-site deletion probability s=1/a. On current count j it replaces j by j−1 with probability js, otherwise leaves it at j. For the comparison we allow any real s in [0,1/m], where m is the maximum count; zero is a padded idle step. The proof concerns exact finite kernels, not a probabilistic model of actual primes.

## Two steps at fixed survival

Let (1−s)(1−t)=q. The two-step count is supported on {j,j−1,j−2}, has mean jq, and has mass j(j−1)st at j−2. For a test function f on the counts, varying the product st at fixed q changes its expected value by

    j(j−1) Δ(st) [f(j)−2f(j−1)+f(j−2)].

Thus increasing st increases every discrete convex payoff. At fixed q, st=1+q−[(1−s)+(1−t)], so it increases exactly when the two log survival exposures −log(1−s), −log(1−t) move closer together. This is a pairwise smoothing move, not a comparison of independent marked sites.

## Why the local comparison survives the rest of the tail

For K_s f(j)=(1−js)f(j)+js f(j−1), put Δf(j)=f(j+1)−f(j). Direct subtraction gives

    Δ² K_s f(j) = [1−(j+2)s] Δ²f(j) + js Δ²f(j−1).

The second term is omitted when j=0. Both coefficients are nonnegative. Hence any common suffix preserves convexity of a payoff. The count kernels also commute, since K_s=I+sD for one fixed operator D. A sequence of pairwise averaging moves on log exposures therefore gives the full majorization comparison after padding by zeros. The initial count may be random; the comparison holds conditional on every starting count, so a shared prefix mixture is permitted.

For a literal clean-tail example, the two legal-denominator banks (342,1736) and (348,1596) have the same survival product 19085/19152. The second is more balanced and gives the larger convex spread. With two initial live sites the exact clearance probabilities are respectively 2/(342·1736) and 2/(348·1596). Adding a common collision-free suffix preserves the one-sided comparison even for a large starting count.

Splitting each exposure into arbitrarily many equal smaller pieces increases the count in convex order and preserves its mean. In the splitting limit the factorial moments converge to those of Binomial(m,q), where q is the total survival product. Thus that binomial dominates the exact tail for every convex payoff, not just the complete-clearance indicator. For random initial count, the corresponding upper law is the conditional binomial mixture, not a binomial at its average count.

## An explicit clearance discount

In the fixed-count case the Poisson-binomial parameters p_i from the linked interlacing proof have mean q. The two-site moment gives

    Σ_i (p_i−q)^2 = m(m−1)q² [1−∏_a (1−1/(a−1)²)].

For a>1, this follows by comparing the exact two-site survival product with q²; the m=1 case has no pair term. Since log(1−x) has second derivative at most −1 on [0,1), Jensen with its quadratic remainder bounds clearance by (1−q)^m times exp(−Σ(p_i−q)^2/2). If some parameter is 1, clearance is zero and the bound holds directly. This is a one-sided finite correction even when a total variation bound is too large to price the rare clearance event.

The replay checks all convex stop-loss payoffs on 2,592 small tail instances and independently reproduces the cited 40-site numerical example. Neither majorization nor interlacing addresses consecutive-prime occurrence.

```js

function K(P,a){return P.map((v,j)=>v*(1-j/a)+(j+1)*(P[j+1]??0)/a)}
function exp(P,f){return P.reduce((s,p,j)=>s+p*f(j),0)}
function Bino(m,q){let p=[1];for(let i=0;i<m;i++){let r=Array(p.length+1).fill(0);for(let j=0;j<p.length;j++){r[j]+=p[j]*(1-q);r[j+1]+=p[j]*q;}p=r;}return p}
let checks=0;
for(let m=1;m<=24;m++)for(let j=1;j<=8;j++){
 let init=Array(m+1).fill(0);init[m]=1;
 let a=Array.from({length:j},(_,i)=>m+2*i+(j%3)),Q=a.reduce((s,d)=>s*(1-1/d),1),P=a.reduce(K,init),I=Bino(m,Q);
 for(let b=0;b<=m;b++){let f=k=>Math.max(k-b,0); if(exp(P,f)>exp(I,f)+1e-9)throw Error("convex order");checks++}
 let A=a[0], step=1-Math.sqrt(1-1/A),split=[1/step,1/step,...a.slice(1)].reduce(K,init);
 if(split[0]+1e-12<P[0])throw Error("split");
}
const ps=Array.from({length:3666},(_,i)=>336+i).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
let P=Array(41).fill(0);P[40]=1;
for(let p of ps)P=K(P,p-11);
const q=ps.reduce((s,p)=>s*(1-1/(p-11)),1),k=ps.reduce((s,p)=>s*(1-1/(p-12)**2),1);
console.log({checks,exact:P[0],binomial:(1-q)**40,mean:40*q,logGapCertificate:40*39*q*q*(1-k)/2});

```
