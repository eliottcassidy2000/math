# Fixed-content repunit variance: Beatty extremizers and Farey slope jumps

For a length-L nonzero binary repunit residue, fix its number k of one-bits, 1≤k<L. Let D_h count its cyclic disagreements at lag h and set A=Σ_(h≥1)2^(−h)D_h. By [the exact carry-variance identity](https://github.com/eliottcassidy2000/math/blob/3189d1881e4f246465a69d2bbb92b1971365ec31/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md), the variance of total weight among all its two-block representations is a positive multiple of A plus a correction depending only on L,k. Thus the following are also the exact variance extremizers.

* **Minimum:** all ones are in a single cyclic interval. The minimum of A is 4(1−2^(−k))(1−2^(−(L−k)))/(1−2^(−L)).
* **Maximum:** place the ones at the integer Beatty positions floor(iL/k), i=0,…,k−1, or rotate this word. These are all maximizers, giving L/gcd(L,k) distinct labeled words. For each j, write d_j=floor(jL/k), e_j=jL−k d_j. Then
```
A_max =
  2/(1−2^(−L)) · [ k(1−2^(1−L)) − Σ_(j=1)^(k−1) 2^(−d_j)(k−e_j/2) ].
```
For example at L=12,k=4, A_min=340/91 and A_max=48/7; the maximum residues are 585,1170,2340. This is an extremum of a carry statistic, not a proof that the same words give the pointwise extrema of central multiplicity.

## Ordered-distance proof

At each lag D_h=2k−2I_h, where I_h is the number of ordered one-pairs at that lag. For cyclic positions x_i in increasing order, extended by x_(i+k)=x_i+L, let d_(i,j)=x_(i+j)−x_i for 1≤j<k. So maximizing A is equivalent to minimizing E=Σ_(i,j)2^(−d_(i,j)), the strictly convex repulsive circular distance energy. This is the same placement mechanism as the classical [most homogeneous lattice-gas configurations](https://arxiv.org/abs/cond-mat/9903163); the calculation here identifies its exact weights for the carry statistic.

For each j the distances sum to jL. On that integer slice convexity makes their contribution minimum exactly when they are floor(jL/k) or ceil(jL/k). The Beatty positions meet this test at every j, proving the formula. To characterize equality, set z_i=k x_i−iL. The rounded-distance conditions give |z_i−z_l|≤k−1 for every pair. Thus with θ=max_i z_i/k, all x_i=floor(iL/k+θ). These words are rotations of the θ=0 word: modulo integer translations, the possible intercepts occupy the grid intervals of size gcd(L,k)/k, which the rotations of the list index visit. Its least cyclic period is L/gcd(L,k), by the displayed Beatty formula and the necessary integrality of the digit count on any smaller period.

For the other extreme, write gaps g_i=x_(i+1)−x_i≥1. On the real simplex with their sum fixed, E is strictly convex, since its j=1 part is a sum of strictly convex one-coordinate functions and the rest is convex. Thus a maximum lies at a vertex: all excess gap length is in one gap. The resulting ones make one run. In each orientation the weighted cross-shore sum is the product of two finite geometric series, namely 2(1−2^(−k))(1−2^(−(L−k))). Periodizing it and counting both orientations gives the minimum of A.

## The limiting slope has one atom for each reduced fraction

If k/L→α∈(0,1), then A_max/L and the maximum variance per bit both converge to
```
V(α)=2α−2 Σ_(j≥1) α φ(j/α),
φ(x)=2^(−floor(x)) (1−{x}/2),  x≥1.
```
This follows by summing the finite maximum formula, with geometrically dominated tails and negligible finite-circle correction. The minimum variance per bit tends to zero. The maximum is symmetric under α↔1−α and is strictly concave. Indeed φ is convex and piecewise linear, and α·φ(j/α) is its convex perspective at fixed j.

The slope of V jumps downward at every rational α=a/b in lowest terms (0<a<b), by the exact amount
```
b·2^(−b)/(1−2^(−b))².
```
It is differentiable at every irrational α, and its distributional second derivative on (0,1) has no continuous part. To derive this, one term α·φ(j/α) has a kink at α=j/m with m integer, of size m·2^(−m−1). At a/b the terms that kink have (j,m)=(ra,rb), so multiplying by 2 and summing gives bΣ_(r≥1)r2^(−rb). The derivative series is absolutely uniform on compact subintervals of (0,1), since floor(j/α)≥j, and each term has only these atomic slope changes. This also proves strict concavity. Summing jumps over all reduced fractions gives exactly 4:
```
Σ_(b≥2) φ_Euler(b) b x^b/(1−x^b)^2
 = Σ_(n≥1) n²x^n − x/(1−x)^2 = 4 at x=1/2.
```
The first equality uses Σ_(b|n)φ_Euler(b)=n. This describes the whole slope drop from +2 to −2, not just a collection of pointwise kinks. In particular the maximizing density is 1/2, where V=2/3. No arithmetic conclusion about twin-prime density follows from this rational structure.

## Archive draws

- [May Zeckendorf and Wythoff geometry](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md) points to mechanical spacing as a stronger mark than average gap. The proof here checks every ranked neighbor distance, not Zeckendorf legality.
- [July Farey runner spectrum](https://github.com/eliottcassidy2000/math/blob/6f7189d61f45a0ffbe0c64a30985dabff84237ea/04-computation/lrc14_Mspectrum_farey_macmini_S65cont54.py) suggested measuring which rational transition is visible. The exact denominator-weighted slope here comes from the geometric carry weights, not a runner bound.
- [October faithful tournament necklaces](https://github.com/eliottcassidy2000/math/blob/109d8615a4791e8c6d23baf650754de7f11e7e57/05-knowledge/results/session103_words_necklaces_20261029/necklaces/FAITHFUL_CHORD_NECKLACES.md) distinguish rotations from labeled objects. The precise period L/gcd(L,k) gives the surviving label multiplicity in this binary family.
- [The mixed histogram error atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a3a8dcfe7134995c37b5a4f6453b9d5573ec55be/abstract-concepts/mersenne-histogram-rank-one-error-cancellation.md) identifies the variance statistic as the leading error on average. Such an average approximation must **not** be used pointwise at the minimizing one-run residue.

## Exact finite audit

```js
const wt=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
function score(l,a){
 const m=(1<<l)-1;let v=0;let b=a;
 for(let h=1;h<l;h++){b=((b<<1)&m)|(b>>(l-1));v+=wt(a^b)*2**(l-h);}
 return v;
}
const exact=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
let words=0, content=0;
for(let L=2;L<=16;L++){
 const B=2**L-1, lo=Array(L).fill(Infinity), hi=Array(L).fill(0), minW=Array.from({length:L},()=>[]),maxW=Array.from({length:L},()=>[]);
 for(let a=1;a<B;a++){
  const k=wt(a),v=score(L,a);
  if(v<lo[k]){lo[k]=v;minW[k]=[];}if(v===lo[k])minW[k].push(a);
  if(v>hi[k]){hi[k]=v;maxW[k]=[];}if(v===hi[k])maxW[k].push(a);words++;
 }
 for(let k=1;k<L;k++){
  if(lo[k]!==4*(2**L-2**k-2**(L-k)+1)||minW[k].length!==L)throw Error("clumped extremizer");
  const x=Array.from({length:k},(_,i)=>Math.floor(i*L/k)), a=x.reduce((m,i)=>m+(1<<i),0);
  if(score(L,a)!==hi[k]||maxW[k].length!==L/gcd(L,k))throw Error("balanced extremizer");
  let v=2*k*(2**L-2);
  for(let j=1;j<k;j++){const d=Math.floor(j*L/k),e=j*L-k*d;v-=2*((k-e)*2**(L-d)+e*2**(L-d-1));}
  if(v!==hi[k])throw Error("upper formula");
  if(L===12&&k===4)exact.push([L,k,lo[k],hi[k],B,maxW[k]]);
  content++;
 }
}
console.log(JSON.stringify({words,content,exact}));
```
