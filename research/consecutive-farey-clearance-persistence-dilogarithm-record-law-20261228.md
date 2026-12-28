# Exact Farey improvement horizon: a dilogarithm law and the first future record register

For uniform t modulo 1, set Y_N=N min_{1≤v≤N}||vt||. Let U_N be the (a.e. unique) minimizing denominator, and D_N the least denominator k>N with strictly smaller error. At rational points with old error zero set D_N=∞; these form a null set. All results here are for the consecutive-speed reference, not arbitrary speed lists.

**Exact joint law.** For 1≤u≤N<k,
```
Pr(U_N=u,D_N=k) = 2/[k(k+u)]   if gcd(u,k)=1,
                   0          otherwise.
```
Conditional on these two denominators, Y_N is uniform on [N/(k+u),N/k] (endpoint conventions on null sets immaterial). In particular
Pr(D_N=k)= (2/k) Σ_{1≤u≤N, (u,k)=1} 1/(k+u).
This is a marked joint law of a current winning runner and its next strict improvement. It is not a resampled renewal model.

**Limit persistence.** With R_N=D_N/N, for every λ≥1,
```
Pr(R_N>λ) = (12/π²) · (−Li₂(−1/λ)) + O(log²(2N)/(λN)).
```
The error is uniform for λ≥1. The joint limit of U_N/N and R_N has density 12/[π² r(r+x)] on 0<x<1<r. In particular R has density 12 log(1+1/r)/(π²r) for r>1, with tail ~12/(π²r); its mean is infinite. In fact D_N has infinite mean for every fixed N. The old clearance density can be bounded and have all moments while this first future record horizon has a heavy tail.

**Low-shelf sidecar.** Conditional on 0<Y_N≤1/2, in the limit X=U_N/N and Y are independent uniform variables on (0,1) and (0,1/2) respectively. The difference 1/Y−R has law X V, where V uniform on (0,1) independent of X,Y. Thus it is independent of Y and has density −log d on (0,1). This retains a next-record displacement, not just the marginal clearance.

## Farey basis and next strict improvement
From the [literal Farey tents](https://github.com/eliottcassidy2000/each-problem/commit/9d231fe4009f1579cdc18df633db8fc895c4024c) and [consecutive-speed marginal density](https://github.com/eliottcassidy2000/math/commit/53203b3d320ff611cdb619ab33d0474c2db3f23b), use a neighboring pair a/u<b/v in Farey order N with u+v>N and bu−av=1. The errors α=u t−a and β=b−v t obey vα+uβ=1. On the left half of the tent α≤β, unique winning denominator is u off the tie point. The columns (a,u),(b,v) are a unimodular integer basis; any candidate (p,k)=m(a,u)+n(b,v) has error |mα−nβ|. Opposite-sign coefficients cannot improve min(α,β), nor can a multiple of just one endpoint vector. For m,n positive, the condition |mα−nβ|<α implies m≥floor(nβ/α). Taking n=1 and m=floor(β/α) achieves the strict improvement (also at an integral ratio). Larger n cannot yield a smaller denominator. Thus
D_N=v+u floor(β/α).
The right half is the symmetric version. This establishes the exact first-improvement denominator rather than a mere candidate among convergents.

Given u≤N<k, the opposite denominator v must be the unique integer v∈(N−u,N] congruent to k mod u. This satisfies the adjacent Farey coprimality condition precisely when gcd(u,k)=1. Moreover m=(k−v)/u≥1. The floor condition cuts α to (1/(k+u),1/k], with physical time length (1/u)(1/k−1/(k+u))=1/[k(k+u)]. There is exactly one orientation of the Farey pair with u on each respective side, yielding the factor two. The argument includes u=1: distinct boundary half-segments, not a double-counted whole interval. The conditional uniform law of Y_N follows since t→α is linear.

## Tail collapse and uniform error
For integer K≥N, summing over k>K in each coprime residue class mod u telescopes (1/k−1/(k+u))/u. Thus
Pr(D_N>K)=2 Σ_{u≤N} (1/u) Σ_{j=1}^u 1/(K+j) · 1_{gcd(u,K+j)=1}.
Alternatively this is simply the probability that the winning denominator at cutoff K is at most N, from the K-Farey tents. Möbius inversion with u=d a and k=d b gives the exact arithmetic expression for K=floor(λN):
2 Σ_{d≤N} μ(d)/d² Σ_{a≤M}(1/a)Σ_{j=1}^a 1/(floor(λM)+j), M=N/d.
Here floor(K/d)=floor(λN/d) and the coprime-free interval indeed has length a, irrespective of whether M is integral.

For a≤M, the harmonic sum differs from log(1+a/(λM)) by O(1/(λM)), uniformly: use integral comparison and shift the integer endpoint by at most one. Hence the summed error, with weight 1/a, is O(H_floor(M)/(λM)). The remaining sum is the Riemann sum of f(x)=log(1+x/λ)/x (f(0)=1/λ), a decreasing function bounded by 1/λ, so integral error O(1/(λM)) including the incomplete cell. The integral is −Li₂(−1/λ); equivalently its alternating power series is Σ_{k≥1}(−1)^(k+1)/(k²λ^k), valid by monotone domination or at λ=1 by alternating convergence. The sum over d of error is O(log²(2N)/(λN)); replacing the μ/d² sum by 6/π² incurs O(1/(λN)), since the integral ≤1/λ. This proves uniform persistence law and the tail ~12/(π²λ). For fixed N, already the u=1 part has mass 2/[k(k+1)] for every k>N, implying infinite mean. More precisely at fixed N, Pr(D_N>K)~(2/K)Σ_{u≤N}φ(u)/u by telescoping each marked residue class.

The exact finite pair formula gives joint convergence by ordinary primitive lattice sums on bounded rectangles in (x,r), with density 12/(π² r(r+x)). Tightness at infinity follows from the tail bound; tightness near x=0 follows from the bounded marginal density obtained by integrating in r≥1. One may also use the exact finite identity for the U marginal, P(U_N=u)=(2/u)Σ_{K=N+1}^{N+u} 1_{(K,u)=1}/K, whose continuum density is (12/π²) log(1+x)/x. These statements average over coprime cells, not over an independent choice of new record. Individual local masses retain φ(k)/k oscillation.

## Low-clearance conditional read
Use the original Farey variables x=u/N, y=v/N, Z=Nα on the left tent. Time has limiting density 12/(π² x) dx dy dZ on 0<x,y≤1, x+y>1, 0<Z<1/(x+y). This follows by Möbius lattice counting on compact x≥ε followed by ε→0 (the total mass for x<ε is O(ε)). The factor two accounts for reflection. On Z≤1/2 the full y interval (1−x,1) is permitted, of length x. Thus X and Z are uniform and independent after conditioning on this shelf; conditional on X,Z, y is uniform on that interval. The exact record formula gives
R = y+x floor((1/Z−y)/x), 1/Z−R=x frac((1/Z−y)/x).
The fractional part is uniform on (0,1) because the y interval has length x; it is independent of X,Z. The discontinuities of the floor occur on measure-zero surfaces, so pushforward convergence follows from the exact limiting density. Product of two independent uniforms has density −log d by integrating over the first variable. These are marked future-record statistics, not merely further moments of Y.

## Exact independent replay
Compute literal Farey order K in each test, sum the time lengths of winning halves whose denominator ≤N, and compare the telescoped formula rationally. Independently enumerate rational sample phases p/q with q>N, skip old tie phases, brute-force the first strictly improved speed through q, and compare to the consecutive Farey basis formula. Completed 896 exact tail comparisons and 53402 literal phase checks.
```javascript
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}function G(a,b){while(b)[a,b]=[b,a%b];return a}function F(a,b=1n){a=BigInt(a);b=BigInt(b);let g=G(a<0n?-a:a,b);return [a/g,b/g]}function add(a,b){return F(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}function sub(a,b){return add(a,[-b[0],b[1]])}function eq(a,b){return a[0]===b[0]&&a[1]===b[1]}
function farey(n){let A=[[0,1]],a=0,b=1,c=1,d=n;while(c<=n){A.push([c,d]);if(c===1&&d===1)break;let k=Math.floor((n+b)/d);[a,b,c,d]=[c,d,k*c-a,k*d-b]}return A}
function verify(){let checks=0,points=0;for(let N=1;N<=40;N++)for(let K=N;K<=Math.min(3*N,N+25);K++){let ff=farey(K),tail=F(0);for(let j=1;j<ff.length;j++){let u=ff[j-1][1],v=ff[j][1];if(u<=N)tail=add(tail,F(1,u*(u+v)));if(v<=N)tail=add(tail,F(1,v*(u+v)))}let pred=F(0);for(let u=1;u<=N;u++)for(let k=K+1;k<=K+u;k++)if(gcd(u,k)===1)pred=add(pred,F(2,u*k));if(!eq(tail,pred))throw Error("tail");checks++}
for(let N=1;N<=18;N++){let ff=farey(N);for(let q=N+1;q<=100;q++)for(let p=1;p<q;p++)if(gcd(p,q)===1){let j=ff.findIndex(([a,b])=>a*q>p*b);if(j<1)throw Error("fraction");let [a,u]=ff[j-1],[b,v]=ff[j],al=u*p-a*q,be=b*q-v*p;if(al===be)continue;let pred=al<be?v+u*Math.floor(be/al):u+v*Math.floor(al/be);let min=q;for(let w=1;w<=N;w++){let a=w*p%q;min=Math.min(min,a,q-a)}let actual=N+1;for(;actual<=q;actual++){let a=actual*p%q;if(Math.min(a,q-a)<min)break}if(actual!==pred)throw Error("record "+[N,p,q,pred,actual]);points++}}return {checks,points}}let out=verify();console.log(out)
```

## Archive bridges
The [Farey triangle denominator density machinery of Cobeli–Zaharescu](https://arxiv.org/abs/math/0511358) separates the primitive lattice point chart from its projection; here physical time weights differ from uniformly chosen adjacent denominators. [Finite Farey collars](https://github.com/eliottcassidy2000/each-problem/commit/4e8f03fc9c3b3852a49336fe200d23d88a44100d), [shifted-grid envelopes](https://github.com/eliottcassidy2000/each-problem/commit/42f32f58cd86a31c424617c4f9ff387f56ed97ee) and [two-band period counting](https://github.com/eliottcassidy2000/math/commit/f0159907df874dc469bbf4b0be8ddfd408a80eab) retain physical low tails and named endpoint intervals. [First-burst Collatz multiplier](https://github.com/eliottcassidy2000/each-problem/commit/8fdd88665d25627c8678821af6ea55e88ccb93c4) illustrates a different heavy-tail mechanism; the Farey horizon is not an independent Collatz renewal model. No unrestricted runner or Collatz conjecture follows.
