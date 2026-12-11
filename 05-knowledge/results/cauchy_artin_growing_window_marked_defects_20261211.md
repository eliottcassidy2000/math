# A growing Artin sieve with marked tournament defects, unconditionally

2026-12-11. For base 6, the [two-place defect example](cauchy_tournament_defects_entanglement_artin_20261211.md) gave exact class weights for a fixed finite sieve. This note proves the same law, with a log-power error, when the sieve cutoff grows as a power of log X. It supplies explicit one-sided bounds for genuine primitive-root primes in each marked sector and identifies exactly which range remains. It does **not** prove the missing density in [Artin's conjecture, part i](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i).

## 1. Statement and exact weights

Let K be the projective 3-division S₄ field of E:y²=x³−144x+672, and L₀=KQ(sqrt(6)). Its group is S₄×C₂. The base-6 2-gate passes iff the C₂ component is nontrivial; the 3-gate passes iff the S₄→S₃ pair-partition action is nonidentity. Thus 20 of the 48 elements pass, of types transposition (6), 3-cycle (8), or 4-cycle (6). Given a type h, let P_h(z) be the expectation of z to the signed edit defect between hT and det-sign(h)T on an independent uniform labelled four-vertex tournament. The finite conditional law is
\[
   P(z)=\frac{6P_{(12)}(z)+8P_{(123)}(z)+6P_{(1234)}(z)}{20}.
\]
It has coefficients [z⁰]P=1/40 and [z¹]P=9/80, by the explicit three rows of the former note.

Put Y=(log X)^η with fixed 0<η<1/6. Let S_Y(X) be the primes p≤X passing every Artin gate at primes ℓ≤Y (except omitted ramified primes). Set
\[
 A_6=\frac5{12}\prod_{\ell\ge5}\left(1-\frac{1}{\ell(\ell-1)}\right).
\]
For any fixed class weight w:S₄→[-1,1] and any fixed δ>0 with η+δ<1/6, the stopped sieve gives
\[
 \sum_{p\in S_Y(X)} w(\operatorname{Frob}_{p,K})
 = A_6\,\bar w\,{\rm Li}(X)
 + O\!\left({\rm Li}(X)\big((\log X)^{-\delta\theta}
                              +(\log X)^{-\eta}\big)\right),
 \qquad 0<\theta<1,
\]
where \bar w is the mean with the three proportions 6:8:6 above. In particular one may choose η=δ=1/16 and θ=3/4, giving a saving 3/64. All constants here can be taken effective. For each nonnegative weight, including any coefficient of P_h, the genuine base-6 primitive-root sum is bounded **above** by this main term plus its error. No corresponding lower bound is established.

## 2. Uniform joint fields through the stopping threshold

For a squarefree d with prime divisors at least 5, set L_d=L₀ product over ℓ|d of Q(zeta_ℓ,6^(1/ℓ)). The group is
\[
     (S_4\times C_2)\times\prod_{\ell\mid d}(\mathbf F_\ell\rtimes\mathbf F_\ell^\times).
\]
Indeed a single ℓ radical splitting field has degree ℓ(ℓ−1), since X^ℓ−6 is Eisenstein at 2. The base field B=L₀Q(zeta_d) has product group: its intersection is abelian in L₀ and hence lies in Q(sqrt(−3),sqrt(6)), ramified only at 2,3, while the positive d here is prime to 6. An abelian extension of Q unramified at all finite primes is trivial. If B contained one ℓth root of 6 it would contain its entire splitting field, contradicting that the quotient's commutator has order ℓ≥5 while the commutator of Gal(B/Q) has order 12. It follows that each radical over B is Galois of degree ℓ, and these extensions have coprime degrees, so their compositum has degree product ℓ over B. This proves the product assertion by the indicated projections. In particular simultaneous splitting for ℓ|d has relative density
\[
             g(d)=\prod_{\ell\mid d}\frac1{\ell(\ell-1)}
\]
independently of the first two gates and the class weight.

The degree n_d is at most 48d². The logarithmic root discriminant is O(log(2d)): start with the fixed field and Q(zeta_d), then use the polynomial discriminants ±ℓ^ℓ6^(ℓ−1) to bound each successive relative discriminant. Only 2,3 and primes of d ramify. If an exceptional zero appears in the [Lagarias–Odlyzko effective Chebotarev theorem](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko-dyslexic.pdf#page=5), it comes from a quadratic subfield by [Stark, Lemma 8](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=152), hence its conductor is O(d), not of order the discriminant of L_d. Stark's effective quadratic bound (Lemma 11) gives 1−beta ≫ d^(−1/2). These facts imply uniform class-count error O(X exp(−c(log X)^ν)) for every d≤(log X)^(η+δ), for some fixed ν>0: the threshold n_d(log |D_Ld|)² is O(d⁶ log²(2d))=o(log X), the ordinary error has exponent c sqrt(log X/n_d), and the exceptional term decays at least as fast as X exp(−c log X/sqrt d) up to harmless factors. For each d only the bounded set of classes in L₀ needs summing, since the other components are identities. Restricting to p>Y and excluding fixed bad primes changes the final result by a polylogarithmic quantity only.

## 3. Stop by the product, not by the size of the largest prime field

For each p let X_ℓ be the indicator of failing the ℓ-gate for 5≤ℓ≤Y. Start with the identity
\[
   \prod_{\ell\in S}(1-X_\ell)=1-\sum_{\ell\in S}X_\ell\prod_{r\in S,\ r>\ell}(1-X_r)
\]
for any ordered list S. Expand recursively in increasing prime order, and stop the expansion at a current product d>D=(log X)^δ, replacing its residual product by 1. Each path gives one squarefree prefix product, and every terminal prefix lies in (D,DY]. Pointwise the absolute truncation error is at most the sum of X_d=product of the X_ℓ over terminal prefixes, since each omitted residual product lies in [0,1]. There is no unbounded number-of-gates factor. This identity controls both sides even for signed w by |w|≤1.

Sum all resulting terms using §2. The total arithmetic field error is a polylogarithmic multiple of the uniform Chebotarev error. The same product-stopping identity applied to independent Bernoulli variables of means g(ℓ) bounds the difference from the expected Euler product by
\[
 \sum_{d>D} g(d) \le D^{-\theta}\prod_{\ell\ge5}(1+\ell^\theta g(\ell))\ll_\theta D^{-\theta},
 \qquad 0<\theta<1.
\]
Here g is supported on the relevant squarefree products. Extending the Euler product past Y costs O(Y^−1). This proves §1 without taking the compositum of all gate fields up to Y or invoking the Riemann hypothesis.

## 4. What remains for the conjecture

For any fixed B≥2, gates \ell between sqrt(X)/(log X)^B and sqrt(X)(log X)^B contribute at most O(X log log X/(log X)²), even without the power condition: [Brun–Titchmarsh](https://doi.org/10.1016/0022-314X(73)90085-5) bounds progression p≡1 mod \ell by O(X/(\ell log X)), and prime reciprocal mass in this narrow logarithmic interval is O(log log X/log X). For larger \ell, p divides some 6^r−1 with r≤sqrt(X)/(log X)^B. The logarithm of the product of these integers is O(X/(log X)^(2B)), and each counted p≥\ell contributes ≫log X, so this part is smaller still.

Thus the missing implication is an o(Li(X)) union bound on **surviving** primes with a failing \ell in
\[
    (\log X)^\eta<\ell<\sqrt X/(\log X)^B.
\]
The marked law supplies finite tests but does not make that range disappear. In particular take w to be the probability that the four-vertex defect is at most one. On the three passing types the weights are 1/4, 1/16, 1/8, respectively. Their conditional mean is 11/80 and every weight is at least 1/16, so the asymptotic
\[
 \sum_{p:\,6\ {\rm primitive}} w(\operatorname{Frob}_{p,K})\sim (11A_6/80)\,{\rm Li}(X)
\]
is **equivalent** to the usual base-6 Artin asymptotic: subtract the proven stopped-sieve asymptotic, and use the positive lower bound to bound the number of lost primes. The single zero-defect coefficient has zero weight on both odd-permutation classes, so it alone cannot justify that reverse implication. This identifies a falsifiable distinction between a finite marked test and an actual solution.

## Three archive draws

- [June tiling cube versus Möbius accounting](https://github.com/eliottcassidy2000/math/commit/d8360fe4a5dbeabdf6cb467c2ab6c075ad56872a): use the explicit inclusion–exclusion tree, not a heuristic independent tail.
- [July character-layer bootstrap](https://github.com/eliottcassidy2000/math/commit/b41a1fce4a08bfeb6e3393f5f150d6a3b9436dfe): give each exact intersection its own product, then bound only the omitted layers.
- [October inclusion–exclusion audit](https://github.com/eliottcassidy2000/math/commit/393f8ab14aef7bee6751a89ef27e04a2838ad8ea): certify the actual finite boundary instead of trusting an aggregate cutoff. Here the terminal products are always in (D,DY], so field degree and analytic uniformity remain checked.

## Replay (Node JS)

```js
const qs=[5,7,11,13,17,19,23], assert=(b,s)=>{if(!b)throw Error(s)};
let cases=0;
for(const D of [1,6,20,40,120,800,4000])for(let bits=0;bits<2**qs.length;bits++){
 const x=qs.map((_,i)=>bits>>i&1);
 const full=Number(!bits);let err=0,deg=0;
 function trunc(i,d){
   deg=Math.max(deg,d);
   if(d>D){err+=Number(x.slice(i).some(Boolean));return 1;}
   let ans=1;for(let j=i;j<qs.length;j++)if(x[j])ans-=trunc(j+1,d*qs[j]);
   return ans;
 }
 const t=trunc(0,1);
 assert(Math.abs(t-full)<=err,"tail envelope");
 assert(deg<=Math.max(1,D*qs.at(-1)),"legal field support");cases++;
}
const P=[[6,0,1/4],[8,1/16,0],[6,0,1/8]];
const w=P.reduce((s,[n,a,b])=>s+n*(a+b),0)/20;
assert(w===11/80,"defect coefficient");
assert(Math.min(...P.map(([,a,b])=>a+b))===1/16,"positive all passing classes");
console.log(cases,"stopped Boolean tests; weighted mean",w);
```
