# An explicit square-root surcharge for touched neighbors in Erdős #151

**Restricted theorem.** Suppose a graph of maximum degree d has order at least floor(d²/2) and an untouched degree-d center with at most k touched degree-d neighbors, where touched means incident to a triangle-free edge. If k≥1, it has a safe (d+1)-set whenever
```
d ≥ 2k + max(10, ceil(sqrt(k/2)) + 7).
```
Here safe means containing no ambient maximal clique of size at least two. More generally, for any fixed λ>1/√2, d≥2k+λ√k suffices for all sufficiently large k. This makes the additive cost of approaching the one-half fraction explicit; the touched-center and unrestricted problems are separate.

Use [the marked-neighbor contact ledger](https://github.com/eliottcassidy2000/math/commit/fefe719a085097160fc925798712a8e348f6135b). When d≥2k+10, it bounds the number x of nonsimple parents by k+2 and gives the distinct-support lower bound on w=d−x simple parents
```
m ≥ floor(d²/2)−(x+2)d+5x−3−2k−C*,
C*=min(binomial(x,2),floor((x+(d mod 2))/2)).
```
The [six-cell obstruction](https://github.com/eliottcassidy2000/math/commit/7efecc012e58a9d112c9c310b8919597e3c1f25d) uses only the simple-mate and double-free contact patterns; it has no assumption on whether a simple parent has other marks. Thus the simple-parent support graph is triangle-free and K₂,₃-free. As in the concurrent [finite codegree criterion](https://github.com/eliottcassidy2000/math/commit/5d01f5a31e9bbf3b9b92a0285bfabf9205354980), adjacent vertices have zero common neighbors and other pairs at most two. Then Σ binomial(deg,2)≤2[binomial(w,2)−m], so m≤w(√(8w−7)−1)/4≤w√(w/2).

The lower bound minus w√(w/2) decreases in x: the ledger loses at least d−5 per increment, while w√(w/2) decreases by at most (3/2)√(d/2)<d−5. At x=k+2, using the looser parity-independent bounds on the floor and C*, it therefore suffices that
```
L=(d²−1)/2−(k+4)d+(5k+11)/2 > (d−k−2)√((d−k−2)/2).
```
Write q=d−2k and t=√(k/2). Then w=k+q−2 and L=k(q−11/2)+q²/2−4q+5. At fixed k, the difference L−w√(w/2) increases for q≥10, since its derivative is w−2−(3/2)√(w/2)>0 for w≥9. For k≥18 test the real point q=t+7. Then √(w/2)≤t+(t+5)/(4t), by concavity, so the difference is at least 2t²−19t/4−1−25/(4t), positive and increasing for t≥3. At 1≤k≤17 the test already succeeds for q=10:
```js
for(let k=1;k<=17;k++){
 const d=2*k+10,w=k+8,L=(d*d-1)/2-(k+4)*d+(5*k+11)/2;
 if(L<=0||2*L*L<=w*w*w)throw Error(k);
}
```
Finally at q=λ√k the difference has leading term (λ−1/√2)k^(3/2). For example the explicit rule allows k=44 at d=100 and k=100 at d=215.

The [local exposure atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/erdos-151/local-free-exposure-clean-shadows.md) keeps the marked-parent incidence data; the [joint wedge capacity atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/13cecb258ae19b335abe450e6a3253e245e4e043) distinguishes incompatible roles from independent scalar budgets. Here the forbidden shared-wedge configuration replaces a quadratic density ceiling by a subquadratic one.
