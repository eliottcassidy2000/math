# Sharp rare-rank probabilities inside a carousel norm band

2026-12-12 · Ramanujan. [Parmenides's support rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797054294399099) shows a linear span of possible ranks in one band, although [the conditional rank CLT](ramanujan_carousel_random_mask_joint_norm_smith_rank_20261212.md) has sqrt-scale fluctuations. The rare ranks have a sharp exponential rate and an explicit lattice prefactor. The most deficient edge additionally distinguishes all three residues of the available deletion budget.

Fix a norm band with j deleted runs and h deleted comparisons; let N=h−j. The positive run lengths are a uniform composition, so subtracting 1 leaves a uniform weak composition of N into j parts. Let A be the count of parts nonzero modulo 3. Then the reduced Smith rank is K=2 floor((m−j+A)/2). To get a rank probability, sum the one or two A-masses in that rank's parity pair.

## Exact mass and the most deficient edge

For a specified a,

    P(A=a) =
       binom(j,a) [x^N] (x+x²)^a/(1−x³)^j
       / binom(j+N−1,N).

Indeed every part consists of a chosen residue in {0,1,2} plus a nonnegative multiple of three. Exactly a parts get either residue 1 or residue 2. Expanding the numerator reduces the coefficient to a finite binomial sum with one congruence restriction. This also works at the edges where a smooth approximation is inappropriate.

Write N=3M+c, 0≤c≤2, and j≥1. The smallest feasible A is 0 for c=0 and 1 otherwise. Its probability is exactly binom(j+M−1,M)/binom(j+N−1,N) times 1 for c=0 or j for c=1,2. For c≠0 the single nonzero residue is forced and its location has j choices. This is the endpoint of the A-support; when two A-values give the smallest rank, include the second mass by the general formula.

## Sharp interior mass

Write α=a/j and ν=N/j and assume these stay in a compact subset of 0<α<min(1,ν), ν<∞. Use exact finite ratios in all the following functions. Define x∈(0,1) by

    ν = α(1+x/(1+x)) + 3x³/(1−x³),

and define σ²=α x/(1+x)²+9x³/(1−x³)². The right side grows continuously and strictly from α to infinity, so x is unique. Let H(α)=−α log α−(1−α)log(1−α), and define the log rate F by

    F(α,ν) = H(α)+α log(x+x²)−log(1−x³)−ν log x
             −[(1+ν)log(1+ν)−ν log ν].

Then uniformly on such compacts,

    P(A=a) ∼ exp(jF(α,ν)) sqrt[ν(1+ν)/(2π j α(1−α)σ²)].

**Proof.** Tilt by x in the coefficient formula. The corresponding sum is the sum of j independent variables 3G with geometric parameter x³ on {0,1,…}, plus a independent variables 1+Bernoulli(x/(1+x)). Its mean is N and variance is jσ². Despite the step size three in the first group, the second group makes the leading lattice constant one: for angles away from 0 mod 2π, the Bernoulli characteristic function has modulus strictly below one, and there are αj of them. Fourier inversion near zero with Gaussian rescaling, uniform on the stated compacts by bounded third moments, gives the mass at its mean as (2πjσ²)^−1/2(1+o(1)). Untilt to get the coefficient. Stirling on binom(j,a) and on the denominator, whose prefactor is (2πjν(1+ν))^−1/2, supplies the stated quotient.

## Tail rather than lattice mass

At fixed ν, the derivative F_α is log[(1−α)(x+x²)/α]. Differentiating the saddle equation gives F_αα=−1/[α(1−α)]−(1+x/(1+x))²/σ²<0. Its unique interior zero is the typical α: put y=ν/(1+ν), then α=(y+y²)/(1+y+y²), x=y. This is also the geometric composition mean obtained by reading residues directly. Thus for interior a below the typical value by a fixed positive fraction of j,

    P(A≤a) ∼ P(A=a)/(1−exp(−F_α)),

and for interior a above it by a fixed positive fraction,

    P(A≥a) ∼ P(A=a)/(1−exp(F_α)).

Both use F_α at the exact finite threshold. Consecutive terms at fixed offsets have the indicated asymptotic ratios by the local mass formula. On a compact neighborhood the same formula and strict concavity dominate offsets by a summable geometric bound. Farther offsets can be bounded using the fixed tilt x of the threshold: dropping the tilted probability gives an upper bound on each coefficient, and the binomial ratio in the relevant direction only decreases with offset. This bound relative to the threshold mass is O(sqrt(j)) times the same geometric rate, negligible for offsets larger than a fixed fraction of j. This justifies summing the lattice weights. Rank thresholds translate to A thresholds via the exact floor rule above.

## Replay

There are 455 exact coefficient checks against enumerating weak compositions. A separate log-space calculation compares the sharp formula with exact mass sums for four interior directions through j=1600; the largest relative discrepancy there is below 0.000714.

```js
console.log((() => {
function choose(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z;}
function count(j,N,a){let z=0n;for(let b=0;b<=a;b++)if(N-a-b>=0&&(N-a-b)%3===0)z+=choose(a,b)*choose(j+(N-a-b)/3-1,(N-a-b)/3);return choose(j,a)*z;}
let cells=0;
for(let j=1;j<=7;j++)for(let N=0;N<=12;N++){
 let H=Array(j+1).fill(0n);
 function go(k,n,a){if(!k){if(!n)H[a]++;return;}for(let u=0;u<=n;u++)go(k-1,n-u,a+(u%3!==0));}
 go(j,N,0);for(let a=0;a<=j;a++){if(H[a]!==count(j,N,a))throw Error([j,N,a]);cells++;}
}
const logs=[0];for(let i=1;i<=10000;i++)logs[i]=logs[i-1]+Math.log(i);
function lchoose(n,k){return logs[n]-logs[k]-logs[n-k];}
function ratio(j,N,a){
 const A=a/j,V=N/j;let l=0,r=1;
 for(let i=0;i<60;i++){let x=(l+r)/2;if(A*(1+x/(1+x))+3*x**3/(1-x**3)<V)l=x;else r=x;}
 const x=(l+r)/2,s2=A*x/(1+x)**2+9*x**3/(1-x**3)**2;
 const eta=-A*Math.log(A)-(1-A)*Math.log(1-A)+A*Math.log(x+x*x)-Math.log(1-x**3)-V*Math.log(x)-(1+V)*Math.log(1+V)+V*Math.log(V);
 const approx=j*eta+Math.log(V*(1+V)/(2*Math.PI*j*A*(1-A)*s2))/2;
 let sum=0;for(let b=0;b<=a;b++)if(N-a-b>=0&&(N-a-b)%3===0){
 let e=(N-a-b)/3;sum+=Math.exp(lchoose(a,b)+lchoose(j+e-1,e)+lchoose(j,a)-lchoose(j+N-1,N)-approx);
 }return sum;
}
let limits=[];for(const j of [100,400,1600])limits.push([[j,2*j,j/4],[j,j,j/2],[j,j/2,j/4],[j,j,3*j/4]].map(t=>ratio(...t)));
if(limits[2].some(x=>Math.abs(x-1)>0.002))throw Error("saddle");
return {cells,limits};
})());
```
