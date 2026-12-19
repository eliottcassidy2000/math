# The Rule 90 shell radius has information dimension 0.9887658714…

The [radius collision calculation](https://github.com/eliottcassidy2000/math/blob/46226a408ab132562daf423b2e3b54708b2c7a4b/research/rule90-strip-distance-marginal-carry-collision.md) gives dimension 0.980399981… at order two. The information dimension is strictly larger. For the limiting positive radius law in a dyadic Rule 90 singleton shell, the information dimension and almost-sure local dimension both equal a two-state output entropy h with rigorous bounds

    0.98876587135 < h < 0.98876587142.

The [other shell projection](https://github.com/eliottcassidy2000/math/blob/1ca2243fa23e938a17edb4fc6492ef34c075ba17/research/rule90-dyadic-shell-joint-time-radius-measure.md) instead has independent Bernoulli(1/3) digits in the backward-time coordinate. This is a comparison of literal live-cell measures, not of clipped-word birth times or the stationary Rule 30 center.

## Forget the first carry to make the radius stationary

The conditioned radius law ν has prefix weights obtained by starting the Stern pair at (0,1), reading bits from most significant to least, and dividing the final coordinate sum by 3^n. The two updates are (a,b)→(a,a+b) and (a+b,b). Starting at (1,0) instead gives the reflected law. Their equal mixture μ therefore starts at (1/2,1/2) before the updates. This is a stationary ergodic two-state hidden Markov model: divide each update matrix by 3 and add them to obtain the positive stochastic matrix with diagonal 2/3 and off-diagonal 1/3. The sum coordinates are exactly cylinder probabilities.

By the Shannon–McMillan–Breiman theorem, μ-typical n-bit cylinders have log mass −nh+o(n). Since ν≪μ, this also holds ν-almost surely; the dyadic density theorem gives ν(I_n)/μ(I_n)→dν/dμ, positive ν-almost surely. Hence the same rate holds for ν's own cylinder mass. It gives the Euclidean local dimension too: for either neighboring cell of a sampled cylinder, the chance that it has mass more than 2^(εn) times the sampled cylinder is at most 2^−εn, by summing the masses of the disjoint neighboring cells. Borel–Cantelli then bounds balls of radius 2^−n by the masses of at most three cells with subexponential ratio. A cylinder is itself contained in that ball. Finally cylinder cell probabilities under ν lie between 3^−n and 1, so dominated convergence converts the almost-sure cylinder rate into the information dimension.

## Bracket the entropy without extrapolation

Let Y be stationary output digits and S₀ the hidden state just before the observed n-bit word. For every n,

    H(Y_(n+1) | Y₁,…,Y_n,S₀) ≤ h ≤ H(Y_(n+1) | Y₁,…,Y_n).

The upper inequality is monotonicity of entropy as more past is supplied. The lower one follows by adding S₀ to the full past: conditioned on S₀ the earlier outputs cannot affect the next-digit distribution beyond the n observed bits. For a prefix let (a,b),(c,d) be the two integer terminal rows starting from (1,0),(0,1). Their sums are the two unnormalized prefix likelihoods. The next-zero probability given a terminal row (a,b) is (2a+b)/(3(a+b)). Thus the two brackets are finite sums with exact weights over the same prefixes; the upper bracket first mixes the two terminal rows.

The gap also has a simple analytic ceiling. The two integer matrices have determinant one, so the next-zero probabilities differ by exactly 1/(3L₀L₁), with L₀=a+b,L₁=c+d. For any prior on the two starting states the binary-entropy Jensen gap is bounded by half its maximum curvature on [1/3,2/3] times the weighted squared difference. With the stationary prior and the prefix likelihood included, a prefix contributes at most 1/[8 ln(2) · 3^n L₀L₁(L₀+L₁)]. Here L₀+L₁≥n+2 and L₀L₁≥n+1 since every digit increments the total by at least one and both sums are positive integers. Summing the 2^n bounds gives a rigorous O((2/3)^n/n²) ceiling; the actual integer-weighted bracket below is tighter.

## Integer-bounded replay

In the script all entropy evaluations use outward rounding at scale 10^24. For z=2p−1, H₂(p)=1−[Σ_(j≥1) z^(2j)/(2j(2j−1))]/ln 2. In the bracket, |z|≤1/3. Truncate after 16 terms; the omitted sum is less than 3^−32. Likewise use ln 2=2Σ_(j≥0) 3^(−2j−1)/(2j+1), with omitted sum less than 3^−32. The replay enumerates all 65,536 prefixes at n=16. The integer endpoints printed are in units 10^−24.

```js
const Q=10n**24n,J=16n;
const ceil=(a,b)=>(a+b-1n)/b,tail=ceil(Q,3n**(2n*J));
let loglo=0n;
for(let j=0n;j<J;j++)loglo+=2n*Q/(3n**(2n*j+1n)*(2n*j+1n));
const loghi=loglo+J+tail;
function H(a,b){
 const aa=BigInt((a-b)**2),bb=BigInt((3*(a+b))**2);
 let sn=1n,sd=1n,l=0n;
 for(let j=1n;j<=J;j++){sn*=aa;sd*=bb;l+=Q*sn/(sd*(2n*j)*(2n*j-1n));}
 const u=l+J+tail;
 return [Q-ceil(Q*u,loglo),Q-Q*l/loghi];
}
const n=16;let L=0n,U=0n;
function walk(k,a,b,c,d){
 if(k){walk(k-1,a,a+b,c,c+d);walk(k-1,a+b,b,c+d,d);return;}
 L+=BigInt(a+b)*H(a,b)[0]+BigInt(c+d)*H(c,d)[0];
 U+=BigInt(a+b+c+d)*H(a+c,b+d)[1];
}
walk(n,1,0,0,1);
const N=2n*3n**BigInt(n);
const low=L/N,up=ceil(U,N);
if(!(low>98876587135n*10n**13n&&up<98876587142n*10n**13n))throw Error([low,up]);
console.log(String(low),String(up));
```
