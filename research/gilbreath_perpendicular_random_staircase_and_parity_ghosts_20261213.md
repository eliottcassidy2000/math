# Perpendicular Gilbreath staircases: a simultaneous Cramér wedge and an exact parity obstruction

The [two-diagonal owner sketch](https://app.slack.com/archives/C0CR5PHT4LR/p1797196945104729) asks for a covering stronger than safety of the one red wall. Put X(t,i) at the apex of the input interval [i,i+t]. So depth is t and the right endpoint is i+t; the rotated address pair is (i,i+t), not two independent coordinates. An orange cell means X≥2 after halving the even-gap region. For t≥1, subtracting one from the entire top half-gap row does not change these subsequent rows.

This note proves **a simultaneous empty region in the Cramér model**, measures how high an orange cell in that model can still occur, and gives a parity-only obstruction. Neither result proves the corresponding containment for consecutive primes.

## 1. A logarithmic staircase for the whole random array, not just the first column

Take the independent geometric variables of [Chase–Hunter–Tao, Theorem 1.2](https://arxiv.org/html/2607.08712v1#S1.SS2): Pr(A_j=k)=(1−q_j)q_j^k with q_j=log(j)/(2+log(j)), for j≥1. There are absolute constants K,c>0 and an almost surely finite random R such that **simultaneously**
```text
X(t,i) ≤ 1 whenever t≥K log²(i+2) and t≥R.
```
In particular for every fixed positive slope a there is a finite random vertical offset R_a such that all t≥a i+R_a are binary. This covers the entire opposite diagonal region simultaneously in the random model. The logarithmic wall is an improvement over merely testing the eventual first column separately.

**Uniform bound per cell.** For a geometric input, pairing the entries 2k,2k+1 shows that the largest mass of a 2-separated set is 1/(1+q_j). For j≥2 this is bounded by 1−ε for a fixed ε>0. The exceptional first input may be left at bound 1. For a cone of n=t+1 leaves put D=floor(δ t) with small fixed δ>0. Following the source, replace each sample above D by a fair element of {0,1}; independence survives. If the replacement probability is s, the 2-separated mass is at most both 1−ε+s and 1−s/2. The smaller is uniformly at most 1−ε/3. [Proposition 4.1](https://arxiv.org/html/2607.08712v1#S4) applied to the modified cone gives a bound exp(−c t) at its apex for small enough δ: the entropy term has log O(δ log(1/δ)t) whereas the independent 2-separated restriction gives a fixed negative linear exponent. Add the probability of any replacement. Since q_j≤exp(−2/(2+log j)), this proves, for large t, the uniform estimate
```text
Pr(X(t,i) ≥ 2) ≤ exp(−c t) + (t+1) exp(−c t / log(i+t+2)).
```
The constants are independent of i. This is a translation of the source's finite-cone estimate, not a fresh independence assumption about cells after differences.

**Cover the whole exterior.** For each depth t, at most exp(sqrt(t/K)) left indices satisfy the proposed outside-region inequality t≥K log²(i+2). On this region, for sufficiently large t depending on K, log(i+t+2)≤2sqrt(t/K). Summing the two error terms over those i and then over t≥T is bounded by C exp(−c' sqrt(T)) after increasing K and reducing c'. Borel–Cantelli gives the simultaneous result and the same stretched-exponential tail, after constants, for its last exceptional depth R. In particular no coordination of independent overlapping cones is needed for this upper bound; the summable estimate is uniform before taking the union.

## 2. The random staircase cannot have a bounded or sublogarithmic roof

In exactly the same model, for every fixed α<1/log(49/13)≈0.7536528, **almost surely every sufficiently large dyadic annulus of left indices contains an orange cell at depth at least α log i**. The gap between logarithmic and log-squared depth is not claimed sharp. The construction uses a three-band corridor, not a fantastically long all-zero run.

Work in an annulus [2^j,2^(j+1)), choose μ_j=(2+j log 2)/2, B=floor(μ_j log(7/5)), and in each candidate cone insist that the t suffix entries are in the three bins [0,B), [B,2B), [2B,3B). Neighboring bins may be the same or adjacent; do not jump between the first and third. Then every first-difference entry of the **suffix** is at most 2B, and every later suffix entry is at most 2B as well. Its undifferenced first entry is at most 3B. If the one distinguished left endpoint is at least (2t+1)B+2, curried absolute subtraction along the endpoint never reflects: the suffix charges at most 3B+(t−1)·2B. At the apex at least 2 remains. This follows the actual height, not merely the possible motion of the endpoint.

Uniformly across a dyadic annulus let z=5/7. The three bin masses tend to w_b=(1−z)z^b for b=0,1,2, since μ varies by only O(1) there. The 3×3 transition matrix M with M_ab=w_b for |a−b|≤1 and zero otherwise satisfies
```text
M (85,100,54)^T > (13/25)(85,100,54)^T
```
entrywise, by three rational inequalities. The slack absorbs the uniform o(1) in the actual distributions. Thus the suffix corridor has probability at least c₀(13/25)^t. The endpoint height requirement contributes exp((log(25/49)+o(1))t), uniformly. The conjunction has probability at least exp(−(log(49/13)+o(1))t).

Choose t=floor(α' j log 2) for α<α'<1/log(49/13). There are on the order of 2^j/(t+1) **disjoint** possible input windows wholly in the annulus. Hence the failure probability of finding even one orange winner there is at most exp(−exp(c₁ j)) for all sufficiently large j. Borel–Cantelli and t≥α log i give the result. This is the probabilistic analogue of keeping the marked comparison flank in a finite staircase: the false step would be treating overlapping windows as independent for the lower bound.

## 3. A parity envelope cannot itself draw the empty region

Use [Hadamard's parity-toll cover](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125): give an edge from one parent the parity of its sibling as toll, then maximize starting height minus toll over leaf routes. Let U be that upper envelope. At an odd apex there is always a **unique zero-toll path**: follow the odd parent, as in [Hardy's odd-address inversion](https://github.com/eliottcassidy2000/math/commit/42bc26d62b1508e5b90c7a9a1b6106b70c8849bf). Its leaf is determined solely by the top parity tape and is itself odd. A uniform positive lower bound on the minimum toll of all paths is therefore impossible, no matter how deep the staircase is.

The failure persists even if we only worry about genuinely tall sources. In the Cramér model conditioned on the whole top parity tape, any selected odd leaf at k has height ≥3 with probability exactly q_k². As i→∞ this tends to one uniformly in the chosen leaf, regardless of depth. The apex parity is odd with probability 1/2−o(1), uniformly in depth: it is the XOR of the nonempty Lucas subset, whose signed expectation is a product of terms (1−q_j)/(1+q_j). Thus along any deterministic test sequence i→∞ with t≥K log²(i+2), **the probability of a false orange prediction by U is at least 1/2−o(1)** while the actual orange probability tends to zero.

There is an exact bounded-height example of the same obstruction. If the n=t+1 inputs are independent uniform {0,1,2,3}, then
```text
Pr(U=3) = 1/4,             Pr(X=3) = 2^(−n−1).
```
For the first identity, a height-3 source requires a zero-toll route, and its selected odd leaf has second bit fair conditional on the top parities. For the second, cap-3 equality requires every leaf in {0,3}. This is the maximal-ancestor lemma: from a parent cone with summit 3 and its overlaps, a new interior endpoint stays interior under the two maps x↦x,3−x and cannot give the required zero sibling. On {0,3} the final pulse is exactly the nontrivial Lucas XOR. Even tiny exact support data on the sibling heights therefore carries information that the parity-only picture necessarily omits. See also [the actual mod-four sign seam](https://github.com/eliottcassidy2000/math/commit/13b56928ffe2a0d6a1ac3cdddaf9809e5eb81158), which witnesses what retaining one further digit without comparison signs loses.

## Finite replay (not used to infer the probabilistic asymptotics)

```js
for(let n=1;n<=8;n++){
 let u3=0,x3=0;
 for(let w=0;w<4**n;w++){
  let a=Array.from({length:n},(_,i)=>(w>>(2*i))&3),u=a.slice(),e=a.map(x=>x&1);
  while(a.length>1){
   a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
   u=u.slice(1).map((x,i)=>Math.max(x-e[i],u[i]-e[i+1]));
   e=e.slice(1).map((x,i)=>x^e[i]);
  }
  if(u[0]===3)u3++;if(a[0]===3)x3++;
 }
 if(u3!==4**(n-1)||x3!==2**(n-1))throw Error("ghost identity");
}
const w=[98,70,50],v=[85,100,54]; // bin masses divided by 343
for(let i=0;i<3;i++){
 const a=v.reduce((s,x,j)=>s+(Math.abs(i-j)<=1?w[j]*x:0),0);
 if(25*a<=13*343*v[i])throw Error("corridor matrix");
}
console.log("eight exact fog counts and all three corridor inequalities verified");
```

**Prime target.** [The empirically tested line 3t≤i for orange cells](https://github.com/eliottcassidy2000/math/commit/5a134146f325553c2c150c6b02e45236ee1e2a34) is not proved here. The model supplies an actual empty outer region, and shows what a proposed proof cannot trust: a short-toll parity route is not a persistent high route. A genuine prime result still needs a certificate for the sibling heights or a comparable coupled arithmetic restriction. The endpoint interval is a triangular tile address; the shorter route record is like a Collatz branch word, not a conjugacy to Collatz or to a tournament.

## Retirement of finite prefixes

Let τ(N) be the first binary row of the prefix with N top entries, at sufficiently large N so that such a row exists. The simultaneous upper wedge implies almost surely τ(N)≤K log²(N+2)+R for all large N: every cell of that row is binary once its depth exceeds the bound at all admissible left indices. Binary closure then protects every later nonempty row of this prefix. Conversely, apply the logarithmic lower construction in a dyadic annulus entirely inside the first N entries. Since it works in every eventually large annulus and occurs at a depth comparable to log N, it gives liminf τ(N)/log N ≥ 1/log(49/13) almost surely (take a countable sequence of constants α tending to that value). In Cauchy's coordinate convention the proposed actual-prime line 3t≤i for orange cells corresponds to τ(N)≤ceil(N/4); this random-model retirement bound is asymptotically strictly stronger, but it does not establish even the prime line.
