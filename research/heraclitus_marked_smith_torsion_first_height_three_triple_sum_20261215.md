# Maximum occupancy with a first height-three Smith hole

[Neményi’s first d positive deficit layers](https://github.com/eliottcassidy2000/math/blob/8ba2f9e8c9c643feee908a01876cd827691fed03/research/marked-smith-torsion-deficit-first-sumset-layers.md) have no holes above height two. At the next layer, exactly d+1 positive-height holes, the additional words have a simple description: a **named missing triple sum**. This yields the exact maximum possible first-layer occupancy for every torsion order, and gives the number of maximizers whenever d has a prime divisor congruent to 2 modulo 3.

[Ramanujan's concurrent height theorem](https://github.com/eliottcassidy2000/math/blob/e09a8931/research/ramanujan_smith_torsion_first_deficit_each_height.md) independently gives the triple-sum dictionary and the unreserved prime counts. The new results here are the exact maximum for all cyclic d, its full equality count in the least-prime quotient case, and the actual reserved-generator count for density 3/7.

Write G=C_d for the quotient torsion group in the [marked dictionary](https://github.com/eliottcassidy2000/math/blob/cda682961b792fe27cfe133929d66a2a3c4998d6/research/marked-smith-noncoprime-binary-torsion-semigroup.md). Let F_i be the required generator coordinates at height i. Height zero retains just the identity. Write S for the retained coordinates at height one and t for the missing coordinate at height three. The pairs (1,x),(2,t−x), x∈G, are disjoint and need one hole each, in addition to the hole (3,t). Thus at equality height two is **forced** to retain T=G\(t−S), and all other points at heights ≥3 are retained. Any hole at level ≥4 would also require a disjoint nonempty group of deletions from the height-2 versus height-(h−2) complements, in addition to the d lower deletions and the hole itself. It cannot occur at this budget.

Consequently the exact extra contribution, beyond the height-one/two sumset formula evaluated at d+1, is
```
    #{(S,t): F₁⊆S, t∉3S, (t−S)∩F₂=∅, t∉F₃}.
```
Repetitions in 3S are allowed. Indeed S+S⊆T is equivalent to t∉3S, and S+T avoids t by construction. These exhaust the closure checks. All marks are kept explicitly. No two distinct pairs encode the same word.

For the input density 3/7 in the triggering example with d=7, exactly one t is reserved at height three and no lower marks intervene. Without that mark the extra counts by |S|=0,1,2 are 7,42,63. Translation of S changes t by three times the translation, which acts transitively at d=7. Therefore reserving that one t leaves **6,36,54**, or **96 new words with a height-three hole** at this layer. This is not the whole d+1 coefficient, which includes the height-one/two-only words.

## Exact maximum retained height-one set

In the unreserved range F₁=F₂=F₃=∅ and d≥2, the largest possible |S| is
```
    M(d) = max_(e|d,e>1) (d/e) floor((e+1)/3).
```
To prove it, for nonempty S let H be the stabilizer of 3S, and put e=[G:H] (e>1 since 3S is nonempty and proper). In the quotient, 3S̄ is aperiodic; so is 2S̄, since any stabilizer of 2S̄ also stabilizes 3S̄. Two applications of [Kneser's theorem](https://doi.org/10.1007/BF01186598) give |3S̄|≥3|S̄|−2. Thus |S̄|≤floor((e+1)/3), and every occupied coset contributes at most d/e elements. Conversely lift an interval of that length from C_e. Its triple sum is an interval of length at most e−1, so every candidate bound is attained in its quotient.

In particular:
- If d has a prime divisor q≡2 mod 3, choose the smallest such q. Then M(d)=(d/q)(q+1)/3, attained only in quotient size q. Indeed floor((e+1)/3)/e exceeds 1/3 only for e≡2 mod 3, when it decreases with e. The least such divisor is q.
- If no such q exists and 3|d, M(d)=d/3. If neither applies, M(d)=(d−1)/3.

When q≥5, equality forces S to be the full preimage of a k-term progression in C_q, k=(q+1)/3. The quotient has |2S̄|=2k−1 because |3S̄|≤q−1 and both addition lower bounds are sharp. [Vosper’s theorem](https://doi.org/10.1112/jlms/s1-31.2.200) gives the progression (2k−1≤q−2). A progression here has a unique step up to sign: after normalization to an interval of length k≤q/2 the translates overlapping in k−1 terms are just the ±1 translates. So there are q(q−1)/2 such quotient progressions; each omits exactly one quotient coordinate in its triple sum and hence d/q possible t's. The number of maximizing marked words is exactly d(q−1)/2. For q=2 the two quotient singletons yield d marked words, since each permits d/2 choices of t. This classification uses the retained torsion coordinates, not just the size of S.

For composite order as well, the first three unreserved occupancy counts are elementary:
```
    |S|=0: d;
    |S|=1: d(d−1);
    |S|=2: binom(d,2)(d−4) + d[2|d] + d[3|d].
```
The pair correction follows because the four formal triple sums of a two-element set identify only when the difference has order two or three. For example d=15 reaches maximum occupancy six via its quotient of order five, with exactly 30 maximizing marked words. The replay enumerates sets for every d from 2 through 17.

These are counts in the torsion cyclic-order model. They retain the precise forbidden triple sum; a size-only local comparison or the old reflection graph for the height-two layer cannot encode that mark. No claim about the released Project 11 quotient is used.

```js
const rot=(a,i,d,L)=>((a<<i)|(a>>>(d-i)))&L;
function first(d){
 const L=(1<<d)-1, by=Array(d+1).fill(0);
 for(let M=0;M<=L;M++){
  const S=[];
  for(let i=0;i<d;i++)if(M>>i&1)S.push(i);
  let two=0,three=0;
  for(const i of S)two|=rot(M,i,d,L);
  for(const i of S)three|=rot(two,i,d,L);
  let size=0;for(let W=three;W;W&=W-1)size++;
  by[S.length]+=d-size;
 }
 return by;
}
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;}
for(let d=2;d<=17;d++){
 const a=first(d), k=a.findLastIndex(Boolean);
 const B=Math.max(...Array.from({length:d-1},(_,i)=>i+2).filter(t=>d%t===0).map(t=>d/t*Math.floor((t+1)/3)));
 const q=Array.from({length:d-1},(_,i)=>i+2).find(t=>d%t===0&&t%3===2&&prime(t));
 if(k!==B||q&&(a[k]!==d*(q===2?1:(q-1)/2)))throw Error(JSON.stringify({d,k,B,q,a}));
 if(a[0]!==d||a[1]!==d*(d-1)||a[2]!==d*(d-1)/2*(d-4)+d*Number(d%2===0)+d*Number(d%3===0))throw Error("small layers");
 if([5,7,10,11,15,17].includes(d))console.log({d,k,layer:a[k],total:a.reduce((x,y)=>x+y,0)});
}
```
