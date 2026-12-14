# Nearby prime-gap shifts disagree at almost every position

The [primorial-run packing estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/0ae6210032928e4d13f122707cd6362b3f2ffb33/abstract-concepts/gilbreath-prime-rank-primorial-run-packing.md) applies at much larger rank shifts, where it only needs to rule out long repeated pieces. For **small** rank shifts a prime-tuple upper sieve can count matching pairs directly. It gives nearly full Hamming separation as well as a lower bound at **sufficiently large fixed moduli** for fixed rank shift. It does not reach a prescribed low bit, such as parity of the half-gaps.

Let N be the number of full prime gaps in the consecutive-prime block in [X,2X], L=log X, and count comparisons g_i versus g_(i+h) with both gaps in the block. Let C_M(h) count matches mod M, with M=∞ denoting exact equality. There is an absolute implied constant such that for 2≤h≤L and 1≤K≤L,
```
 C_M(h)/N ≪ K^(-1) + K² h/L + K³ h/M .
```
For h=1 the corresponding bound is `K^(-1)+K/L+K²/M`. In particular:
- For exact equality the match proportion is O((h/L)^(1/3)) if h≥2 and O(L^(-1/2)) if h=1.
- If h=o(min(L,M)), the modular match proportion goes to zero, uniformly, for example by the choice K=(min(L,M)/h)^(1/4).
- For every fixed h and desired error ε>0, every fixed M sufficiently large in terms of h and ε gives C_M(h)≤εN for all sufficiently large X. More quantitatively take M≥C_ε h. No result at a specified small M such as 4 or 8 is claimed.

## Charge long spans, then count the prime quadruples

Write a=g_i, b=p_(i+h)−p_i, c=g_(i+h), A=ceil(KL) and B=ceil(KhL). Discard comparisons with a>A, b>B, or c>A. The total sum of a or c is at most X, and each actual gap is counted at most h times in the sum of b. Thus at most O(N/K) comparisons are discarded by the prime number theorem. For h≥2, b>a and every remaining match gives four **distinct** primes at offsets 0,a,b,b+c. This map counts each original comparison at most once as a choice of the start and these offsets. Write c=a+M u, so |u|≤A/M, or simply u=0 in the exact case. The upper-bound sieve for each fixed distinct shift tuple gives O(X·singular_series/L^4+1), uniformly here (all offsets are polylogarithmic): see [Chojecki, Lemma 2](https://www.ulam.ai/research/erdos852.pdf#page=2) for the sieve bound and the related distinct-gap problem.

Here the mean singular series is bounded *uniformly in the coefficient M*, rather than applying an affine-family estimate whose constant can depend on that coefficient. For each nonzero absolute shift difference d put `F(d)=∏_(p|d)(1+C/p)` for a fixed sufficiently large C; take F(0)=0 in averages. The singular series is bounded by an absolute constant times the product of F over the six shift differences. This follows by using the distinct-shift Euler factor 1+O(p^(−2)) except when a prime divides a difference, and bounding the finitely many small primes separately. The six forms are a, b, b+c, b−a, b+c−a and c. With c=a+M u, every form has coefficient ±1 in a or b, even when M varies.

For any of these forms f, over its chosen a or b interval of length U≥L and offsets of size at most Y=O(L^3), the average of F(|f|)^6 is bounded. Indeed expand this multiplicative weight as a divisor sum with squarefree coefficient g(d) and g(p)=O(1/p). The number of multiples of d in the interval is at most U/d+O(1); splitting positive and negative values costs only a constant. The term Σ g(d)/d converges, and the other term U^(−1)Σ_(d≤Y)g(d)≪U^(−1)(log(2Y))^C is bounded. Hölder now gives a bounded mean for the singular series on the full rectangular box in (a,b,u), hence also bounds its sum on the admissible subregion 1≤c≤A, b>a. The box has O(AB(1+A/M)) choices. Divide the sieve estimate by N≈X/L to obtain the two displayed sieve terms. For h=1 we instead have b=a and three distinct primes with offsets 0,a,a+c. The same argument uses the three differences a,c,a+c and O(A(1+A/M)) choices, with L^3 instead of L^4.

## Near-periods cannot cluster

The same proof works for any subblock of at least a fixed positive fraction of N, with constants depending on that fraction: the charging span stays at most X. Compare a collection of translations of the gap tape on one common subblock, all within [X,2X]. If two shifts differ by d=o(min(L,M)), their pairwise Hamming distance is (1−o(1)) times the common subblock length. Therefore they cannot both match the same proposed word on more than a (1/2+constant) fraction of that subblock. The triangle inequality prices the two matches against their pairwise disagreement. This transfers exact/fine-prime arithmetic to a packing statement; it does not estimate fixed mod-4 prime-index sign correlations.

## Replay and scope

The finite replay checks the charging identity and counts 140 examples. For X=5,000,000 there are 316,065 gaps. At rank shifts 1,2,8 the exact match counts are 9,941, 22,439 and 21,675; the counts mod 128 are 9,945, 22,439 and 21,679. The displayed asymptotic bound does not infer a rate from these data.

Archive comparisons: the [rank-displaced terminal collar](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) charges cycle length; here the [thin witness cluster](https://github.com/eliottcassidy2000/math/commit/090d537daf12d3eed7f0b282d818977e2f361eb8) move becomes a count of the four physical endpoints, reducing to three only at shift one. The gap-sieve argument neither supplies consecutive-prime realizability to the wheel inverse nor bounds an integer wall height.

```js
function primes(N){const c=new Uint8Array(N+1),z=[];for(let i=2;i<=N;i++)if(!c[i]){
 z.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)c[j]=1;
}return z;}
const P=primes(10000000);let tests=0,ret=[];
for(const X of [10000,100000,1000000,5000000]){
 const p=P.filter(i=>i>=X&&i<=2*X),g=p.slice(1).map((v,i)=>v-p[i]),A=Math.ceil(4*Math.log(X)),n=g.length;
 for(const h of [1,2,3,4,8,16,32])for(const M of [8,32,128,512,Infinity]){
  let match=0,heavy=0,seen=new Set;
  for(let i=0;i+h<n;i++){
   const a=g[i],b=p[i+h]-p[i],c=g[i+h],yes=M===Infinity?a===c:(a-c)%M===0;
   match+=+yes;
   if(a>A||b>A*h||c>A){heavy++;continue;}
   if(yes){
    if(h===1? b!==a:b<=a)throw Error("rank shapes");
    const key=[p[i],a,b,c].join();if(seen.has(key))throw Error("not injective");
    seen.add(key);
   }
  }
  if(heavy>3*X/A+2)throw Error("charge");
  tests++;if(X===5000000&&[1,2,8].includes(h)&&(M===128||M===Infinity))ret.push({n,h,M:Number.isFinite(M)?M:"exact",match,all:n-h});
 }
}
console.log({tests,ret});
```
