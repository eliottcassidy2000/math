# Dual-code expurgation improves the stopped Gilbreath forecast bank

**Scope.** Fair raw parity and biased divided bits in the iid cap-two fold. Approximation in TV by history-dependent mixtures of shared whole-future laws at a known cut, uniformly over histories. Nothing here applies iid statistics to prime gaps or constructs an online register.

**Result.** Write c=|1−2q|, g=2c/(1+c), B=log₂(1+g), and h for binary entropy. For g/(1+g)<d<1/2 put H=h(d) and F=H+d log₂ g. A forecast bank of polynomial-log overhead and ε exponent at most
```
 max{ 2/(3−F), 2H/(2−B+H) }
```
exists uniformly in the cut. Both terms are strictly less than the unrestricted sampling exponent 2/(3−B). At q=1/4, take d=181/400: H≈0.99348001, F≈0.72878448, and the exponent is less than **0.881**. This improves the [parallel upper bound 0.883769…](https://github.com/eliottcassidy2000/math/commit/7d8d6e2adc24f76b180727db88bd2d050d455525). The [Walsh-shell lower bound](https://github.com/eliottcassidy2000/math/commit/a0d42c7577b4519858e6a7a34177309bacfd7174) still leaves a gap.

The mismatch-conditioned refinement in section 3 improves the quarter-bias upper exponent further to **below 0.8701**.

## 1. Replace sampling with a whole subspace

Complement the output if q>1/2, then make X,Y conditionally independent binary symmetric outputs of one fair latent bit u, with crossover a=(1−√c)/2. Denote their joint marginal by P and the one-site product at u by R_u. The one-bit average relative second-moment optimum is already [known to be sharp](https://github.com/eliottcassidy2000/math/commit/91ee91da5118b23c131249e45bed0f81a57c5f10); do not change the one-site split.

The likelihood Gram kernel is
```
 G(u,v) = Σ_(x,y) R_u(x,y) R_v(x,y) / P(x,y)
        = 1 + g·(−1)^(u XOR v).
```
The equal diagonal is the average relative second moment 1+g, and averaging the other index gives 1, fixing the off-diagonal. In n sites choose latent words uniformly from a binary subspace C instead of taking independent samples. Let Q_C be the resulting joint output law. Tensor the kernel and expand in Walsh characters. The average character on C is one on its dual and zero elsewhere, giving the **exact identity**
```
 χ²(Q_C || P^⊗n) = Σ_(w in C^perp, w≠0) g^wt(w).
```
This is the dual weight enumerator with a specific crossover-dependent fugacity. The weight-enumerator mechanism is the character calculation behind [MacWilliams's 1963 paper](https://www.terpconnect.umd.edu/~abarg/ECC/macwilliams1963.pdf); compare the earlier [named Pascal audit](https://github.com/eliottcassidy2000/math/commit/abb879e4ad524547f97b9e569f167ac2573524dd), which gives a code's distance from localized inverse supports instead.

Choose a uniformly random dual of dimension n−m. Every nonzero word belongs to it with probability ≤2^−m. If m≥nH+O(log(n+1)) with the additive constant taken large enough, the expected count of strictly sub-dn nonzero words is at most 1/4 by the binomial entropy bound. The expected weighted contribution of words of weight ≥dn is at most (n+1)2^(nF−m): the binomial exponent h(x)+x log₂ g is decreasing for x≥d. Markov gives a dual with no low words and total remaining weight ≤4(n+1)2^(nF−m). The primal bank has 2^m states. If the proposed m exceeds n, the exact 2^n bank is always available.

Joint TV is at most half the square root of χ². Replace the synthesized input marginal by the uniform law to turn joint error into average conditional error, losing at most a factor two. At least half the old words then have small row error. At most n+1 common-XOR translates cover all words by the union bound, with only a polynomial cost in bank size. Thus for conditional error η the subspace bank has size, up to polynomial factors,
```
 max(2^(nH), 2^(nF) η^−2).
```
Keep also the ordinary sampling bank of size poly(n)·2^(nB)η^−2 and the exact bank. The shift argument can be applied to Q_C even if C has small projection: each latent conditional is full support because 0<a<1/2, so every posterior is defined.

## 2. Optimize over the first-1 strata

Use the [known-cut factorization and error allocation](https://github.com/eliottcassidy2000/math/commit/8b79793570f1307a580c235b1216efde47ee8bef). Put L=ceil(log₂(4/ε)); for open-gate length n<L charge about ε·2^n/L conditional TV, and truncate the remaining geometric tail. The decoder inverts the fixed triangular map, inserts the observed first 1, then adds the fair tail. Hence it suffices to bound the largest bank exponent in x=n/L, ignoring polynomial factors:
```
 min( x, 2−(2−B)x, max(Hx, 2−(2−F)x) ).
```
Distribute the minimum over the maximum. The branch with F peaks no higher than at the crossing with x, i.e. 2/(3−F). The branch with H peaks no higher than at its crossing with the ordinary-sampling line, i.e. 2H/(2−B+H). This proves the result. The strict gain follows from F<B (unique maximum before d) and H<1. The supplied d is rational and the numerical margin can also be checked by bounding ordinary logarithms with the series for 2 atanh((x−1)/(x+1)).

**Next test.** The remaining rate is a weighted-enumerator optimization, not a search over alternate one-bit latent distributions. Explicit code families or a better uniform simulation bound can be inserted in exactly the same first-1 budget.

## 3. Combine the code with the mismatch conditioning

The [parallel mismatch-stratum argument](https://github.com/eliottcassidy2000/math/commit/a863c316b6a7f3dc50751044eb6c10f994807a87) improves the independent-sampling upper bound. It is compatible with dual expurgation and improves the bound here too.

Let r=1−min(q,1−q) be the agreement probability and let b²=4c/(1+c)². The agreement set A is iid Bernoulli(r), *independently of the latent word*, under both the target and every synthesized bank. Conditioned on A, an agreeing first bit has sign bias ±b given the latent bit; a disagreeing first bit is fair. Hence the conditional χ² loss is exactly
```
 Σ_{0≠w∈C^perp : supp(w)⊆A} (b²)^wt(w).
```
Use the same random m-dimensional primal as above. Condition on the good event that the dual has no nonzero word lighter than dn, whose probability is ≥3/4 when m≥Hn+O(log(n+1)). For a fixed A, the conditional expected χ² loss over the good codes is at most (4/3)2^−m times the sum over **all** masks contained in A with weight ≥dn, weighted by b² per occupied site. The factor 4/3 is valid without independence of the good event and any dual incidence. Cauchy–Schwarz inside each A turns this into an upper bound for conditional TV; it is important to take the square root before averaging over A.

For any u≥1 the all-mask sum after truncation is ≤u^(−dn)(1+u b²)^|A|. Thus the average joint TV over good codes is at most a constant times
```
 2^(−m/2) · u^(−dn/2) · (1−r+r√(1+u b²))^n.
```
Some fixed good code does at least this well. The same common-XOR shifts make the conditional row error uniform. The iid sampling argument conditioned on A gives the competing bank with u=1 and no distance constraint, as in the linked parallel result. Therefore the formula in section 2 still holds with
```
 B = 2 log₂(1−r+r√(1+b²)),
 F = 2 log₂(1−r+r√(1+u b²)) − d log₂ u,
 H = h(d).
```
At q=1/4 take d=883/2000, u=4/3, r=3/4, b²=8/9. Then the two branches are 0.8700069… and 0.8700126…, giving a quarter-bias upper exponent **below 0.8701**. The [current Walsh-projector lower exponent](https://github.com/eliottcassidy2000/abstract-structures/commit/0cd68afcf42e1be03b001b68829261a6fff435d7) is log₂ φ≈0.694242. This is an achievable interval, not a sharp equality. In this version the two sources of improvement are distinct: likelihood averaging over the revealed agreement set, and the impossibility of a low-weight dual direction in a good code.

## Replay

All 90 binary subspaces of lengths one through four, using exact integers at q=3/8. Direct Gram averages are compared with the dual-weight expression.

```js
// Node.js: exact kernel for q=3/8 and all binary subspaces through length four.
const r=[[9n,3n,3n,1n],[1n,3n,3n,9n]],p=[5n,3n,3n,5n];
for(let u=0;u<2;u++)for(let v=0;v<2;v++){
 let t=0n;for(let i=0;i<4;i++)t+=r[u][i]*r[v][i]*(15n/p[i]);
 if(t!==48n*(u===v?7n:3n))throw Error("stationary kernel");
}
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
let checks=0;
for(let n=1;n<=4;n++){
 const size=1<<n,S=[[0]],keys=new Set(["0"]);
 for(let i=0;i<S.length;i++)for(let w=0;w<size;w++){
  if(S[i].includes(w))continue;
  const C=S[i].concat(S[i].map(u=>u^w)).sort((a,b)=>a-b),k=C.join(",");
  if(!keys.has(k)){keys.add(k);S.push(C);}
 }
 for(const C of S){
  let left=0n,right=0n;
  for(const u of C)for(const v of C){const w=pop(u^v);left+=7n**BigInt(n-w)*3n**BigInt(w);}
  for(let f=0;f<size;f++)if(C.every(u=>!(pop(u&f)&1))){
   const w=pop(f);right+=5n**BigInt(n-w)*2n**BigInt(w);
  }
  if(left!==right*BigInt(C.length)**2n)throw Error("dual identity");
  checks++;
 }
}
console.log({checks});
```
