# All chained filtration averages are unlike-pair matchings

The [weighted Project 11 filtration audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/afff8421ba4262d9f4468f44613bd5ac840aa15c/sources/project11-filtration-weighted-midpoint-threshold-and-order-bias.md) finds order bias for the three individual bracketings. This extends the same **model tripod**, with endpoints X_i at distance ρ from the common midpoint M, to any multiset of copies. No weighted new call site in the original Lean is assumed.

Let N>0 be the total number of equal-weight leaves and n_i their color multiplicities on the endpoint rays. At each binary node use the relative sizes of its two leaf sets as the two weights. Then every possible output of every bracket tree is classified by the following formula.

**Exact reachability.** The output lies on ray i at distance ρr/N for every integer r in
```
max(0,2n_i−N) ≤ r ≤ min(n_i, N−2 max_{j≠i} n_j),
r ≡ N mod 2.
```
Here r=0 means the common point independently of i, and if there is only one ray take the maximum over other counts to be zero. Every attainable value can even be achieved by a sequential ordering of the leaves. The formula works for any number of rays as long as all distinct endpoint geodesics go through the common midpoint and the endpoint radii coincide.

**Proof.** Record a subtree's radial location as a residual **mass** equal to its normalized distance from M multiplied by its number of leaves. Combining two nodes from the same ray adds those masses. Combining different rays cancels the smaller against the larger and keeps the difference on the surviving ray. Thus a tree cancels only disjoint pairs of unlike leaves; any uncancelled leaves must have a single color. To leave r copies of color i, delete those copies. The remaining multiset can be completely matched across unlike colors exactly if its size is even and no remaining color exceeds half of it. Necessity follows by looking at how many partners that color has. Sufficiency: repeatedly match one item from each of the two largest remaining colors; the half constraint is invariant (an unchosen color at the previous half would have been among the two largest). The inequalities above are just these conditions written in terms of r. Arrange the matched pairs consecutively, then put the residual leaves last; the sequential average returns to M after every pair and realizes the claimed radius.

In particular with all three counts equal and even total N, the same leaf multiset can give the intrinsic midpoint or an erroneous radius as large as ρ/3. With equal counts and odd total, no binary scheme returns the midpoint; the closest attainable radius is exactly ρ/N. With a strict majority, the direction is invariant but the bracketing may overstate its radius. This sharpens the distinction between majority identification and computing the intrinsic average.

## Uniform shuffling has a short bias tail under strict balance

Let the ordering be uniformly random with the counts fixed, and R its final residual mass. For every r≥1,
```
Pr[R ≥ r and final ray = i] ≤ binom(N,n_i−r)/binom(N,n_i)      when n_i≤N/2,
```
with binomial coefficient zero outside the ordinary range. After the last return to M, the online state cannot switch rays without passing M (the copies have unit masses). Project the suffix to +1 on color i and −1 elsewhere; if its last residual is at least r, some reversed prefix of this sign word reaches r. The binary sign word is uniform over walks with n_i upsteps. Reflect steps through their first visit to r. This bijects paths that reach r with paths ending 2r lower (their endpoint ≤−2r ensures they visit −r, so the inverse exists). Taking the ratio proves the bound. With p_i=n_i/N<1/2, the ratio is at most (p_i/(1−p_i))^r. Thus under any fixed margin from half, the final **metric** deviation is O(ρ/N) in expectation, with a geometric tail for the rescaled radius, even though the worst ordering can produce macroscopic bias. In the equal three-color case the tail is at most 3·2^(−r). This is a bound on shuffling, not a statement that it always removes the false direction.

For a proposed point at radius ρs on ray i the objective is ρ²[1+s²+2(1−2p_i)s]. Hence the metric deviation and the excess squared-loss objective need not have the same order: under strict balance the linear term remains. The arithmetic place kernels are unchanged by this model read.

Three archive guides: the [tournament vote dictionary](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcb884f38d9a74421beccfcf058/07-reflections/fkn-arrow-and-the-tournament-as-a-vote.md) feeds the distinction between a majority mark and pairwise cancellation; the [planar weighted midpoint network](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcb884f38d9a74421beccfcf058/05-knowledge/results/nc2_weighted_midpoint_overnight_hexagon_sep05.md) motivates retaining marked path order; and the [resonant peel archive](https://github.com/eliottcassidy2000/math/blob/3b97e015e0cc52f235f3c67c9b4807acf3ca46e1/01-canon/theorems/THM-891-resonant-peel-cross-section-cancellation.md) motivates the pair-cancellation ledger. None identifies a common integral pivot.

Replay compares the exact interval with all sequential outcomes for every triple of counts of total at most 10 (286 count triples).

```js
console.log((()=>{
function allowed(n){let N=n.reduce((a,b)=>a+b,0),s=new Set();for(let i=0;i<n.length;i++)for(let m=0;m<=n[i];m++){if((m-N)%2)continue;const left=n.map((v,j)=>v-(i===j?m:0));if(2*Math.max(...left)<=N-m)s.add(m?i+":"+m:"M");}return s;}
let checked=0,maxN=10;const cache=new Map();
function states(n){const k=n.join();if(cache.has(k))return cache.get(k);const S=new Set();if(n.every(t=>t===0))S.add("M");else for(let i=0;i<n.length;i++){if(!n[i])continue;let A=n.slice();A[i]--;for(let z of states(A)){if(z==="M"){S.add(i+":1");continue;}let [j,m]=z.split(":").map(Number);S.add(i===j?i+":"+(m+1):m===1?"M":j+":"+(m-1));}}cache.set(k,S);return S;}
for(let a=0;a<=maxN;a++)for(let b=0;b<=maxN-a;b++)for(let c=0;c<=maxN-a-b;c++){let n=[a,b,c],A=allowed(n),B=states(n);if(A.size!==B.size||[...A].some(x=>!B.has(x)))throw Error(n.join(","));checked++;}
return {checked,example:[...allowed([4,4,2])].sort(),equalOdd:[...allowed([3,3,3])].sort()};
})());
```
