# First-hit Collatz tape count at every eligible odd depth: a ladder-loss law

2026-12-25. Extends the [cyclic first-hit record result](https://github.com/eliottcassidy2000/each-problem/commit/ddb4052699ee6705b272018e80026cdf4e1ceaa5). This is a count of first smaller inverse endpoints, not a claim about arbitrary later rivals or forward descent.

Let α=log₂3, K_k=floor(αk), δ_k={αk}. Formal inverse tapes have E increment 1, O increment 1−α, so S_j=j−α(number of O's). A first-hit tape has S_j>0 at all nonempty proper prefixes, S_K<0. At length K_k denote its count F_k and set B_k=binom(K_k,k)/K_k. Necessarily δ_k≤α−1; all such depths are possible (put all E before all O). Let p=1/α and q=1−p, the centered Bernoulli tilt. For the centered random walk let D be the positive overshoot at its first strict negative passage.

**Theorem**
```
F_k / B_k = P(D ≥ δ_k) + O(k^(-1/2)).
```
The constant is independent of δ_k. Thus at *every* eligible large k, not merely records or convergents, F_k=Θ(2^(fk)/k^(3/2)), f=α log₂α−(α−1)log₂(α−1). The lower constant can be taken positive uniformly since P(D≥δ_k)≥p (the single O step). At ineligible depths F_k=0. Moreover F_k=B_k iff δ_k is a new lower record.

## Exact loss-factorization before taking limits

Use independent formal variables x,y marking E,O counts, and let F(x,y) enumerate all strict first-passage words. Let M(x,y) enumerate words whose proper and final partial sums are nonnegative (including empty). Every word has a unique decomposition at its global minimum among all cumulative sums, since α irrational prevents nonzero equal partial sums. The prefix ending at the global minimum is a concatenation of successive strictly descending ladder words, and the suffix is nonnegative. Conversely any such concatenation and suffix makes a unique word with that minimum. Hence
```
1/(1−x−y) = M/(1−F).
```
The sign of a monomial x^e y^k is that of e−(α−1)k. The formal logarithm of M has only positive-weight nonconstant terms and the logarithm of 1−F only negative-weight nonconstant terms. Project log(1/(1−x−y)) onto negative weights to get
```
−log(1−F) = Σ_(n−α k<0) binom(n,k) x^(n−k)y^k / n.
```
This proves the exact ladder formula without an independence assertion about actual inverse paths. Restrict negative losses to <1. Then each summand with odd count k has length K_k, and multiplication is ordinary convolution subject to no fractional-loss wrap:
```
B_k=F_k+Σ_(m≥2) (1/m) Σ_(k₁+...+k_m=k, δ₁+...+δ_m=δ_k) ∏F_(k_i).
```
Here every k_i≥1 and δ_i means δ_(k_i). This also proves record sufficiency. If k is eligible and not a record, select j<k with δ_j<δ_k. Then δ_(k−j)=δ_k−δ_j, both losses lie below α−1, and both F's are positive (all E first). The m=2 term is positive, so strict inequality. If k is ineligible F_k=0, while a record must be eligible since δ_1=α−1. Thus record necessity follows as well. The literal cyclic obstruction is concatenating two such first-hit tapes: from any interior start the remainder of that segment has negative sum, so the cyclic word has no good rotation.

## Uniform asymptotic overshoot multiplier

Normalize each coefficient with its centered Bernoulli word probability:
```
b_k=B_k p^k q^(K_k−k),  h_k=F_k p^k q^(K_k−k).
```
At fixed K_k the mean k is within O(1) of pK_k. Stirling therefore gives b_k=c k^(−3/2)(1+O(1/k)), uniformly, with c>0. In particular B=Σb_j<∞, Σ_(j>J)b_j=O(J^(−1/2)), and Σ_(j≤J) j b_j=O(√J). Let b denote the whole formal negative-loss series restricted to losses <1, which suffices in every coefficient used below. The formal identity gives h=1−exp(−b) on this range; each product is subject to loss addition without wrap.

For the m-fold coefficient c_m(k) of b^m with total loss δ_k, define L_(m−1)(δ)=Σ ∏b_(j_i) over m−1 positive indices with sum of their losses <δ (no restriction on total index). Set L_0=1 for δ>0. We claim uniformly in k and δ_k:
```
c_m(k)/b_k = m L_(m−1)(δ_k) + O(k^(−1/2) C^m m^5).
```
Proof: tuples with one index >k/2 have a unique such index; choose its place (m ways). For remaining indices summing to s<k/2, the no-wrap condition is exactly total loss <δ_k, since δ_(k−s)=δ_k−sum(loss) in that case. Moreover b_(k−s)/b_k=1+O((s+1)/k), uniformly by Stirling. The error from this replacement is bounded using Σ_(j≤k)j b_j=O(√k), by O(m² max(1,B)^m/√k). Dropping the restriction s<k/2 in the resulting sum costs at most a union bound over an index ≥k/(2(m−1)), hence at most O(m^(5/2) max(1,B)^m/√k). For remaining tuples with no index >k/2, choose a largest index ≥k/m and a second index ≥k/(2(m−1)); the former has b_j/b_k≤C m^(3/2) and is determined by the remaining indices. The tail bound on the latter gives O(m^4 max(1,B)^m/√k). The m=1 case is exact; constants can be enlarged to cover small k or m>k. This proves the claimed bound. All comparisons are absolute so the alternating exponential expansion is safe.

Now divide h_k=Σ_(m≥1)(−1)^(m−1)c_m(k)/m! by b_k. The error sums to O(k^(−1/2)); the leading expression is
```
Σ_(r≥0) (−1)^r L_r(δ_k)/r!
 = 1 − Σ_(δ_j<δ_k) h_j
 = P(D≥δ_k).
```
The first equality follows from exp(−b)=1−h on losses <δ_k<1. The second follows from first-passage probabilities: all possible overshoots are in (0,α−1], and passage occurs almost surely. For completeness, the bounded centered nondegenerate walk exits [0,R] almost surely (a long all-odd run forces an exit). Optional stopping gives probability of exit through R at most (α−1)/(R+α−1); let R→∞. No assumption of an atom-free overshoot distribution has been used, so the formula is valid even near arbitrarily close loss-record boundaries.

## Transfer to distinct integer residue classes

Peers' first-hit affine offset argument shows proper margins dominate normalized subtraction at heights exceeding a fixed power of k (via the two-log lower bound); actual integer legality is still one ternary cylinder. Their conditional occupation argument for small affine offsets used the record-depth denominator Θ(K^(−3/2)). The present theorem supplies that denominator uniformly at every eligible k. In particular whenever the same two-ended ballot/local upper bound is used, the expected normalized offset remains O(1), so a fixed fraction of tapes have bounded offset; distinct tapes with common input give different inverse endpoints in a bounded integer interval, bounding multiplicity by a constant. Thus the record-only lower count of distinct ternary classes extends to all eligible depths, with physical counting at height Y≫3^k and the log-form height threshold. This does not locate least representatives once Y is shorter than the cylinder period.

## Exact checks

80 depths independently replayed with BigInt comparisons 2^j versus 3^o, exact binomials and the coefficient identity multiplied by k! K_k. Record iff equality also independently checked. Example counts k=1,2,3,4,6,7,9,11,12: 1,1,0,2,7,30,113,525,2652. The first non-record eligible depth is 4, ratio 4/5. At k=26 ratio about .7783467; k=53 is a record and gives 1122428422670255691408 first-hit tapes.

```js
function replay(N){let p2=[1n],p3=[1n];for(let j=1;j<=2*N;j++){p2.push(p2[j-1]*2n);p3.push(p3[j-1]*3n)}let F=[0n],K=[0],B=[0n],fact=[1n],deltaCmp=(a,b)=>p3[a]*p2[K[b]]<p3[b]*p2[K[a]];for(let k=1;k<=N;k++){let q=K[k-1];while(p2[q+1]<p3[k])q++;K[k]=q;fact.push(fact[k-1]*BigInt(k));let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(q-j+1)/BigInt(j);B[k]=c;let v=Array(k+1).fill(0n);v[0]=1n;let f=0n;for(let j=1;j<=q;j++){let w=Array(k+1).fill(0n);for(let o=0;o<=Math.min(k,j);o++){let x=v[o]+(o?v[o-1]:0n);if(j===q&&o===k)f=x;else if(p2[j]>p3[o])w[o]=x}v=w}F[k]=f;}
let checks=0;for(let k=1;k<=N;k++){let eta=fact[k],dp=Array(k+1).fill(0n);dp[0]=1n;let lhs=F[k]*eta;for(let m=2;m<=k;m++){let v=Array(k+1).fill(0n); // m=2 case needs dp for previous convolution
if(m===2){dp=F.slice(0,k+1);}
for(let n=1;n<=k;n++)for(let j=1;j<n;j++)if(K[j]+K[n-j]===K[n])v[n]+=dp[n-j]*F[j];dp=v;lhs+=dp[k]*(eta/BigInt(m));}
if(lhs*BigInt(K[k])!==B[k]*eta)throw Error("identity "+k);
let rec=true;for(let j=1;j<k;j++)if(deltaCmp(j,k))rec=false;
if((F[k]*BigInt(K[k])===B[k])!==rec)throw Error("record "+k);checks++;}
return{checks,rows:[...Array(N)].map((_,i)=>i+1).filter(k=>k<=12||k===26||k===53||k===100||k===N).map(k=>[k,K[k],String(F[k]),Number(F[k])*K[k]/Number(B[k])])}}

console.log(replay(80));
```

## Cross-topic dictionary

[First-exit versus return](https://github.com/eliottcassidy2000/abstract-structures/blob/d1745f2f7a4965ee6da9c1ba3fa7d805d4380ab5/abstract-concepts/first-exit-first-return-shared-contact-register.md) and [lattice ballot diagonal](https://github.com/eliottcassidy2000/math/commit/41b8068f0680795be7771abd37aeed6de16f6ca5) retain all proper prefixes; the formula here converts the named prefix condition into a formal negative-loss factorization. Compare [adaptive inverse cover](https://github.com/eliottcassidy2000/math/commit/6b6ae108738086be8e4d43923a7a5728bc42585d), where feasible prefixes concatenate with an actual sheet, and [sparse tournament transfer](https://github.com/eliottcassidy2000/math/commit/96fc38a02675d171f2f263bd3c79fd09e29e825c), where boundary-compatible local moves can be composed. The signed loss is the extra register that prevents falsely multiplying counts as if every cyclic word has a good cut. No conclusion for actual prime-selected Gilbreath paths follows without their own loss/legality law.
