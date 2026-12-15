# Adaptive partner reads can beat the fixed-bin reinforcement budget

**PROVED (score variance).** In the equal-block Prüfer reconnection model, reveal the first half of the partner labels. For each remaining draw, ask one bit: **was this label seen in the first half?** This retains a limiting fraction
\[
\frac14+\frac{1}{4(\sqrt e-1)}=0.6353735\ldots
\]
of the full reinforcement score variance. Revealing only that first half retains 1/4, and a predetermined binary bin at each remaining position still retains only 1/4 in the limit. Any scheme with only binary reports from the start, even choosing their bins adaptively, retains at most 1/(q−1) of the score variance. These are not total-variation claims.

## Model and finite identity

Use the centered collision score from the [fixed-bin law](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md). Under the equal-size independent baseline, X_1,…,X_k are iid uniform on q labels and B is the sum of q·1_{X_s=X_t}−1 over all s<t. Its variance is binom(k,2)(q−1): terms on distinct pairs are orthogonal, even when they share one endpoint. The observed score means E[B|reports], equivalently the projection of the infinitesimal Pólya score at zero inverse concentration. Indeed the first derivative of the full Pólya word log likelihood there is B by differentiating the factors (1+q·previous_count·parameter)/(1+time·parameter).

Take n initial exact reports, followed by m=k−n bits using the seen set of that prefix. Let U be the number of unseen labels at time n. The exact projected variance is
```
binom(n,2)(q−1) + m n² E[U/(q−U)] + binom(m,2) Pr(U>0).
```
The prefix-pair term is known. Conditional on the prefix, the projected prefix-to-a-tail score is −n on the unseen bin and nU/(q−U) on the seen bin. Its mean is zero and its variance is n²U/(q−U). The tail-to-tail kernel is the centered collision score on the two bin probabilities, hence conditionally centered in either argument, with variance one when both bins exist (zero otherwise). It is orthogonal to the prefix-to-tail sum by this centering. All conditional means of tail terms are zero, so the prefix term is orthogonal as well.

With k=q−2 and n/q→α in (0,1), U/q→exp(−α) in probability: empty indicators have nonpositive covariance and expectation (1−1/q)^n. The expectation of the ratio converges too. For sufficiently small fixed ε>0 the probability of ≤εq seen labels is bounded by 2^q ε^n, exponentially small, while the ratio there is at most q−1. Off that event the ratio is bounded. The exact fraction therefore tends to
```
α² + 2(1−α)α²/(exp(α)−1).
```

## Why neither fixed rotations nor binary-from-start can do this

Let V=1^perp in ordinary Euclidean R^q and let v(X)=sqrt(q)(e_X−1/q). The latent collision kernel is the dot product v(X)·v(Y). On reading a bin at time t, write w_t=E[v(X_t)|reports through t]. A selected partition with r_t nonempty bins gives conditional covariance P_t for w_t, the orthogonal projection onto its centered bin-constant subspace, of rank d_t=r_t−1. Given a consistent report sequence, its constraints on the X_t factor as one set per coordinate, because every chosen partition is a function of past reports. Thus the projected score is the sum of w_s·w_t, and its centered increments are S_{t−1}·w_t for S_{t−1}=sum_{s<t}w_s. Consequently:
```
Var(observed score) = sum_t E[S_{t−1}^T P_t S_{t−1}]
                    ≤ sum_s (k−s) E[d_s].
```
The inequality uses P_t≤I and E||S_{t−1}||²=sum_{s<t}E[d_s]. This proves the all-binary bound, and the upper fraction 2α−α² for n~αq exact reports followed by adaptive bits.

If the projections are fixed in advance, the exact formula is instead sum_{s<t} tr(P_s P_t), also derived in the [concurrent rotating-pool note](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md). Each pair involving a binary endpoint then contributes at most one. Even cycling through every possible binary partition in a predetermined schedule buys only O(k²) variance beyond the known prefix, compared to order q³. Equal fixed partitions recover the usual rank formula. The adaptivity is in the *choice of contrast*, not hiding an extra label in the report: the reader can reconstruct the seen set from the already exposed prefix.

## Archive and scope

The [calibrated null atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/1fdaae1729c1b2ab1cbf8e4871cc43013b1e9e6a/marked-matching-walk/calibrated-port-null-gaussian-gap.md) isolates the reinforcement direction, and the [independent noisy-port result](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) supplies the fixed-channel control. That singular-value law does not apply to this history-dependent observer. The operative mark is membership in the set of previous exact reports; erasing the mark or choosing a fixed partition loses order q³ information. This says nothing about the optimal adaptive design, critical TV, nonuniform size profiles, or whether any fixed cut of this shape is likely. It is not a proof about Gilbreath or absolute shtukas.

## Exact replay (JavaScript)

```js
for (let q=2;q<=5;q++) for(let k=2;k<=5;k++) for(let n=1;n<k;n++){
  const m=k-n, groups=new Map();
  for(let a=0;a<q**k;a++){
    let j=a, x=Array.from({length:k},()=>{const b=j%q;j=Math.floor(j/q);return b;});
    const seen=new Set(x.slice(0,n)), u=q-seen.size;
    const key=x.slice(0,n).join(',')+'|'+x.slice(n).map(y=>+seen.has(y)).join('');
    let b=0; for(let s=0;s<k;s++)for(let t=s+1;t<k;t++)b+=(x[s]===x[t]?q:0)-1;
    const g=groups.get(key)??{s:0,w:0,u};g.s+=b;g.w++;groups.set(key,g);
  }
  const L=60n**5n;
  const lhs=[...groups.values()].reduce((a,g)=>a+BigInt(g.s)**2n*(L/BigInt(g.w)),0n);
  let c=0n,d=0n;
  for(let a=0;a<q**n;a++){let j=a;const z=new Set();for(let s=0;s<n;s++){z.add(j%q);j=Math.floor(j/q)}
    const u=q-z.size;c+=BigInt(u)*(L/BigInt(z.size));d+=BigInt(u>0);
  }
  const choose2=x=>x*(x-1)/2;
  const rhs=BigInt(choose2(n)*(q-1))*L*BigInt(q)**BigInt(k)
    +(BigInt(m*n*n)*c+BigInt(choose2(m))*d*L)*BigInt(q)**BigInt(m);
  if(lhs!==rhs)throw Error([q,k,n,lhs,rhs]);
}
console.log('40 finite checks passed');
```
