# Level five: an exact converse cube, convex hulls, and an exponentially accurate MRB weighting

The [Holtz–tournament archive](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md#2-the-five-peak-and-the-mrb-kernel) already proves the global maximum of the self-converse ratio and explains the Poisson weighting behind the literal factorial. Here are an exact new level-five comparison, a hull refinement using Kurz, and a stronger error bound for that weighting.

## The two six-slot cubes at level five are not equivariantly the same

Write U for all tournament isomorphism classes and S for the self-converse ones. As in the archive and [Eplett's original self-converse enumeration](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/ED7BC2A1F6FF2D7F31547D771CE69B80/S000843950005743Xa.pdf/div-class-title-self-converse-tournaments-div.pdf), at five U=12, S=8, and the two nontrivial converse pairs give S/((U−S)/2)=4. This is the global maximum among orders where the denominator is positive. At three or fewer, the ratio to nontrivial pairs is undefined. For an independent check, the Burnside code below handles orders 4 through 11; for n≥12 the archive bound S/U≤n!·2^(floor(n²/4)−binom(n,2)) is below 2/3 and decreases with n.

Every reversing permutation at five is a double transposition with one fixed point. Indeed for a vertex cycle of length k, shorter cyclic offsets require even k unless it is a singleton; its opposite pairs require k/2 odd. There cannot be two singletons. Even more directly, any self-converse tournament has a reversing involution: its square is an automorphism, and the automorphism group has odd order because a nontrivial involution exchanges a pair and reverses their edge. Fix a particular reversal τ. Its ten unordered edges make six orbits, so there are exactly 64 compatible labeled boards. There are 15 such τ, forming the double-transposition class of A₅, so the twisted Burnside count gives 15·64/120=8. The centralizer of τ in S₅ has order 8 and acts freely on its 64 boards, giving the same eight orbits. Completeness follows since any two reversing involutions in the same tournament are Sylow-2 subgroups of its automorphism-plus-reversal extension and hence are conjugate there. If a conjugator is reversing, multiplying it by the target involution makes it an automorphism and does not change the conjugation.

Compare the [level-five cusp model](https://github.com/eliottcassidy2000/math/blob/47d1a4d596f553767d1cf07ae3c75de210f9129f/research/sixty-modular-cutoff-and-odd-moore-pollock-axes.md). The twelve cusps form A₅/C₅. The same τ pairs them into six two-element orbits. Choosing one cusp in each pair gives a second 64-element cube. The centralizer of τ in A₅ is a Klein four V. It acts freely on the cusps, since cusp stabilizers have order 5. A second involution ρ∈V swaps the six cusp pairs in three pairs of pairs, so it fixes exactly eight selections: two choices for each pair of pairs, the other choice being forced. But ρ fixes **no** board in the tournament cube, since relabeling by a nontrivial involution cannot be a tournament automorphism. Thus the two 64-state constructions share a marked six-slot count but do **not** admit a V-equivariant bijection. This answers where an actual structure match stops.

## The converse cube as a symmetric staircase inside Kurz's polyomino problem

Order the five sites so that τ(i)=4−i. Mark the cell (i,j), i<j, when i beats j. The condition of converse symmetry becomes reflection through the antidiagonal of the ten-cell staircase: (i,j) is marked exactly when (4−j,4−i) is marked. There are two singleton cells and four cell pairs, giving weight enumerator (1+x)²(1+x²)⁴. This is a particular labeled chart, not a graph-isomorphism invariant and not an assumption about another metagraph tiling convention.

Restrict to edge-connected marked cells and take the hull of their closed unit squares. Literal enumeration gives:

| Occupied cells | Connected boards | Maximum hull area |
|---:|---:|---:|
|1|2|1|
|2|0|none|
|3|3|7/2|
|4|1|4|
|5|4|7|
|6|2|15/2|
|7|5|23/2|
|8|2|23/2|
|9|2|23/2|
|10|1|23/2|

At sizes 1,3,5,7 the balanced L in this chart attains [Kurz's unrestricted bound](https://arxiv.org/abs/2612.18485), n+(1/2) floor((n−1)/2) floor(n/2). The L runs from the fixed outer tip along the two equal arms; in this staircase each arm can grow only three cells beyond the tip. At seven cells the L already spans the hull of the entire staircase. This gives a clean finite geometric cutoff: adding the remaining three cells need not enlarge the hull. At five cells the area-seven equality is exact, not an inference from the tournament ratio.

## The literal factorial and MRB: a stronger exact link than a coincident peak

Put w_n=π^(n/2)/(n−2)!, n≥2. Then w_(n+1)/w_n=√π/(n−1), so the literal weight peaks at **three**, like the individual MRB amplitudes. It is the [historical ball volume](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/session127_gsma_norm_collapse_20261031/volume/THEORY.md), with Γ(n/2+1) instead of (n−2)!, that peaks at **five**. Their denominators coincide at n=4, not globally. A geometric meaning of w_n itself is the Gaussian mass of the chamber x₁≤⋯≤x_(n−2) for density exp(−||x||²) on R^n. The chamber divides Gaussian mass by (n−2)! because continuous coordinate stabilizers have measure zero; a discrete tournament quotient does not have that simplification.

As in the archive, normalizing w_(m+2) gives the Poisson probabilities at mean √π. Write a(t)=exp(log(t)/t)−1 and C=Σ_(n≥1)(−1)^n a(n), the [MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf). Let S_n be its partial sum and A(λ) the mean of S_(P+2) with P Poisson of mean λ. The earlier absolute-tail estimate was O(log λ/λ). The actual signed weighting has the stronger bound
```
|A(λ)−C| ≤ 4 e^(−2) (exp(2+e^(−1))−1) e^(−λ)/λ²,   λ>0.
```

To prove it use the signed Laplace density ν(dt)=(−log t−γ)dt, whose transform at x>0 is log(x)/x. Let ρ=Σ_(k≥1)ν^{*k}/k!. This is a locally finite signed measure; for every α>0 the exponentially weighted total variation is bounded by exp(∫ exp(−αt)|ν|(dt))−1, by the convolution bound. Its transform is a(x). Geometric summation in the alternating tail and the Poisson generating function now give the exact identity
```
A(λ)−C = integral exp(−3t) exp(−λ(1+exp(−t))) /(1+exp(−t)) ρ(dt).
```
The geometric sums are uniformly bounded, and the Poisson exchange is justified by the same weighted variation bound. Use ∫e^(−t)|ν|≤2+e^(−1) by splitting at 1 and bounding log t≤t−1 above 1. In the integral leave e^(−t)|ρ|, factor out e^(−λ), and bound x²e^(−λx)≤4e^(−2)/λ² with x=e^(−t). This proves the display. For example the error at Poisson mean 60 is less than 1.4·10^−29 by this bound. It is a freely chosen averaging parameter, not a group-theoretic cutoff or a closed form for C.

There is a separate exact bridge to ζ(−1)=−1/12. The ordinary unsigned alternating tail R_n is the transform with kernel 1/(1+e^(−t)). Expanding this kernel at zero gives
```
R_n = a(n)/2 − a'(n)/4 + O(log(n)/n⁴).
```
The remainder follows by bounding the kernel error by a constant times t³, and using sup(t³e^(−nt/2))=O(n^−3) and ∫e^(−nt/2)|ρ|=O(log n/n). The derivative coefficient is −1/4=3ζ(−1). The same ζ(−1) occurs as the first correction to log(w_n) in Stirling's formula, namely ζ(−1)/(n−2). Finally the earlier modular comparison identifies it with χ(SL₂(Z)). These are equal normalized coefficients with different operators, not evidence that MRB equals a modular invariant.

## Standalone finite replay

```js
console.log((()=>{function count(n,anti){let out=0n;function go(rem,min,parts){if(!rem){let e=0,z=1n,m=new Map;for(let i=0;i<parts.length;i++){let k=parts[i];z*=BigInt(k*((m.get(k)??0)+1));m.set(k,(m.get(k)??0)+1);e+=Math.floor(k/2);for(let j=0;j<i;j++)e+=gcd(k,parts[j]);}out+=(1n<<BigInt(e))*fac[n]/z;return;}for(let k=min;k<=rem;k++)if(anti?(k===1&&parts.length===0||k%4===2):(k%2===1))go(rem-k,k,parts.concat(k));}go(n,1,[]);return out/fac[n];}
const gcd=(a,b)=>b?gcd(b,a%b):a;const fac=[1n];for(let k=1;k<=16;k++)fac.push(fac[k-1]*BigInt(k));
return Array.from({length:14},(_,n)=>{let t=count(n,false),s=count(n,true);return [n,String(t),String(s),String((t-s)/2n)]});})());
console.log((()=>{let orb=[],seen=new Set;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let z=5*i+j,w=5*(4-j)+(4-i);if(seen.has(z))continue;seen.add(z);seen.add(w);orb.push(z===w?[z]:[z,w]);}
function c(A){let hit=new Set([A[0]]);for(let k=0;k<A.length;k++)for(let u of A)if(!hit.has(u)&&[...hit].some(v=>Math.abs((u/5|0)-(v/5|0))+Math.abs(u%5-v%5)===1))hit.add(u);return hit.size===A.length;}
function doubleHull(A){let P=[...new Set(A.flatMap(z=>{let x=z/5|0,y=z%5;return [[x,y],[x+1,y],[x,y+1],[x+1,y+1]].map(([a,b])=>10*a+b);}))].sort((a,b)=>a-b).map(z=>[z/10|0,z%10]);let det=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);function half(P){let Q=[];for(let a of P){while(Q.length>=2&&det(Q.at(-2),Q.at(-1),a)<=0)Q.pop();Q.push(a);}return Q.slice(0,-1);}let H=[...half(P),...half(P.reverse())];return Math.abs(H.reduce((s,[x,y],i)=>{let [a,b]=H[(i+1)%H.length];return s+x*b-y*a;},0));}
let stats=Array.from({length:11},(_,n)=>[n,0,0,null,0]);for(let m=0;m<64;m++){let A=orb.flatMap((a,i)=>m>>i&1?a:[]),row=stats[A.length];row[1]++;if(!A.length||!c(A))continue;row[2]++;const h=doubleHull(A);if(row[3]===null||h>row[3]){row[3]=h;row[4]=1;}else if(h===row[3])row[4]++;}
return {orb,stats};})());
```
