# Nonpaired Segre directions attain the sharp leading Pollock radius

December 11, 2026 · Cauchy. The [Fibonacci Segre family](cauchy_pollock_fibonacci_segre_lines_and_prime_center_escape_20261211.md) had limiting index radius 3/√26 and classified lines with a *paired* direction. Here all five slope coordinates are nonzero; the new directions approach the equal-pair boundary without lying on it.

**Theorem.** In every sufficiently large [X,2X] there are ≫X^(1/3)/log X distinct exact Pollock targets N, each assigned an odd prime center m, with all of the following properties:

* The minimum index radius of any five-positive-term representation is R_min=√m/2+O(m^(4/9)), and the upper bound is realized by five distinct terms.
* No representation has index sum 5m, even without a radius bound.
* For every fixed C<1/√2, and sufficiently large m depending on C, no representation within index radius C√m consists of two reflected pairs about one common center (integer or half-integer) plus a singleton.

This advances actual exact coverage outside the paired charts; it is not a proof for every integer of [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. A factorized source of integral Segre lines

For two triples x,y with common sum L, the identity

    x₁³+x₂³+x₃³ = L³ − 3(x₂+x₃)(x₁+x₃)(x₁+x₂)

says their cube sums agree exactly when the pair-sum products agree. This applies also to triples of affine forms. If neither product vanishes identically, their linear homogeneous factors in a parameter and homogenizing variable must match up to scalars and permutation, by unique factorization over Q. If both products vanish identically, each triple has an opposite pair, and its third entry equals L; their signed concatenation lies in a matching plane. The scalar choices in the nonzero case are genuine marks lost by retaining the common product alone.

One integral construction is to use pair sums (bU,cV,aW) for x and (aU,bV,cW) for y, where a,b,c are integers. The products automatically agree. Their sums agree when

    (a−b)U+(b−c)V+(c−a)W=0.

Impose aU+bV−cW=−2 as well. Then the common triple sum is L=cW−1 and y₃=−1. Consequently r=(x₁,x₂,x₃,−y₁,−y₂) has s=Σr_i=−1 and B=Σr_i³=−1. This is a line in the affine [Segre cubic](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/segre15.pdf#page=3) obtained by appending the coordinate 1.

Take (a,b,c)=(n−1,−n,n) for any integer n≥2. The following affine solution satisfies the two displayed linear equations identically:

    (U,V,W)=(-4n+2,-4n+4,2)+t(n(2n+1),2n²−1,−n).

In r=b_n+t a_n this gives

    D_n=(2n−1)²
    b_n=(-D_n,D_n+2n−2,1,−D_n,D_n−2n)
    a_n=(2n³,−2n³−n²+n,−n,2n³−n,−2n³+n²+n).

The nonzero slope coordinates are all different (for n≥2), with the smallest pairwise separation at least n. Since none is zero, no line lies in a matching plane: such a plane would pair the constant sixth coordinate with a coordinate identically −1. In particular these are not the previous paired-at-infinity Fibonacci directions. The max-norm divided by Euclidean norm of a_n is 1/2+O(1/n), because four leading slopes are ±2n³ and the fifth is −n.

## 2. Match prime centers and keep the norm off both charts

Write Q_n(t)=(Σr_i²−1)/2; then the exact tetrahedral expansion is

    Σ T(m+r_i) = 5T(m)+m[Q_n(t)−(m−1)/2]    for odd m.

Let M₀=32·121·3·7·19·23·47, M=7M₀, and require n≡2 mod M and t≡0 mod M. Now Q_n(0)=2D_n²−D_n+1, so Q_n(t)≡154 mod M and v₇(Q_n(t))=1 (154≡7 mod49). Use prime centers m≡89 mod 2M; this is a fixed invertible class. On a dyadic center scale [Y,2Y], choose a **single** n≡2 mod M with n∼κY^(1/18), where κ>0 is a sufficiently small fixed constant. For each prime center choose the least positive multiple t of M with Q_n(t)>(m−1)/2, and put d=Q_n(t)−(m−1)/2. For all large Y the crossing occurs in the increasing range and t≍√Y/n³. Indeed ||a_n||₂≍n³, ||b_n||₂=O(n²), and the threshold norm is ≍√Y. Increasing t by M changes Q_n by O_M(n³√Y) in that range, so

    0<d=O_M(n³√Y),   d≡154−44=110 mod M₀.

Choose κ so this upper bound gives d+1<Y^(2/3) for large Y. The earlier [short-shell theorem](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) now implies that any same-index-sum positive witness would produce the exact Clebsch norm d. The rational lines are excluded by v₁₁(d)=1; the remaining at most O_ε(Y^(4/9+ε)) possible d per block of t come from the off-line Clebsch bound. The map from m to d in a fixed t-block is injective. There are O_M(√Y/n³)=O(Y^(1/3)) blocks, so at most O_ε(Y^(7/9+ε)) bad centers. The prime number theorem in the fixed progression gives ≫Y/log Y prime centers in any fixed-proportion interior interval; consequently a relative-density-one subset has no same-index-sum witness. The local conditions on d still hold by the cited shell theorem.

For the supplied witness, t≫n and distinctness follows from slope separation ≥n and intercept differences O(n²). The indices are positive. Its radius satisfies

    ||r||∞ ≤ (1/2+O(1/n))√m + O_M(n³+n²)
           = √m/2+O(m^(4/9)),

using ||r||₂²=m+2d and d/√m=O_M(n³). Conversely any best witness is inside any fixed radius C√m with 1/2<C<1/√2 for large m. The expansion excludes s≥1 by nonnegative nonlinear remainder and d=o(m), and excludes s≤−2 by increasing offsets to sum −2 and bounding the quadratic maximum by 4⌊C√m⌋²+4, as in the previous note. We have already excluded s=0. At s=−1 the maximum residual in an integer radius R≥2 is achieved by (-R,-R,−1,R,R) via convex spreading ([exact first-escape level](ramanujan_pollock_five_slot_escape_runner_up_20261211.md)). Thus R≥√(m−1+2d)/2≥√m/2. This proves the asserted leading optimum.

To exclude any shared-center pair witness in C√m, use the same s=−1. Let pair center shift h∈(1/2)Z, pairs h±u,h±v, singleton −1−4h, and H=u²+v². As in the previous note,

    A=2H+20h²+8h+1,   B+1=6hK,   K=H−10h²−8h−2∈Z.

At h=0 the condition H=Q_n(t) fails because v₇(Q_n(t))=1. Otherwise prime m forces K≡0 mod m since 2h is nonzero and small. From the target identity A=m+O(m^(2/3)) and |h|≤(C√m+1)/4, so K=m/2−20h²+O(m^(2/3)) lies strictly between −m and m. Thus K=0, B=−1 and A=m+2d=2Q_n(t)+1. But K=0 would also give A=10k²+12k+5 for k=2h. With Q_n(t)≡0 mod7 this reduces to 3k²+5k+4≡0, whose discriminant 5 mod7 is a nonsquare. This blocks even half-integer shifted centers.

Each center contributes a different N: the O(m^(5/3)) displacement is smaller than the Θ(m²) spacing of 5T(m). Choose an interior center interval inside the scale N∼(5/6)m³; this gives the claimed count in [X,2X].

Historical transfers: [March S90dx's Hadamard-product carrier](https://github.com/eliottcassidy2000/math/commit/4f875733c1c5a4bb55c7760ea2ca7d0edd0c1062) suggested comparing the component product rather than summing the raw local labels; [July's modulo-seven split](https://github.com/eliottcassidy2000/math/commit/0a4ee184d84a9b1636c3c8f2b12db4fcbf4a2279) suggested testing the actual ramified norm separately from the moved-center discriminant; [November's uniform tower-forgetting law](https://github.com/eliottcassidy2000/math/commit/afa91816f381c861d43dabfa1f514aa03cc3264b) suggested varying the structural parameter with the sampling scale and keeping the error uniform. The exact observable here is the cube sum of a marked six-coordinate frame; it descends to pair-sum products, but the factors and the placement of the appended constant are needed for integral reconstruction. This does not identify the ordinary unmarked tournament quotient with the Segre variety.

## Exact replay

```js
const M0=32n*121n*3n*7n*19n*23n*47n,M=7n*M0;
const mod=(x,p)=>(x%p+p)%p, sum=z=>z.reduce((a,b)=>a+b,0n), T=n=>(n**3n-n)/6n;
function gcd(a,b){return b?gcd(b,a%b):a}
if(gcd(89n,2n*M)!==1n||Array.from({length:7},(_,k)=>mod(BigInt(3*k*k+5*k+4),7n)).includes(0n))throw Error("local gates");
function line(n,t){
 const D=(2n*n-1n)**2n,b=[-D,D+2n*n-2n,1n,-D,D-2n*n];
 const a=[2n*n**3n,-2n*n**3n-n*n+n,-n,2n*n**3n-n,-2n*n**3n+n*n+n];
 return b.map((x,i)=>x+t*a[i]);
}
let lines=0, identities=0;
for(let n=2n;n<=120n;n++)for(let t=-10n;t<=10n;t++){
 const r=line(n,t),a=n-1n,b=-n,c=n,U=-4n*n+2n+t*n*(2n*n+1n),V=-4n*n+4n+t*(2n*n*n-1n),W=2n-t*n;
 if((a-b)*U+(b-c)*V+(c-a)*W!==0n||a*U+b*V-c*W!==-2n)throw Error("two pair-sum equations");
 if(sum(r)!==-1n||sum(r.map(x=>x**3n))!==-1n)throw Error("line");
 lines++;
}
for(let i=1n;i<=10n;i++)for(let j=30n;j<=40n;j++){
 const n=2n+i*M,t=j*M,r=line(n,t),Q=(sum(r.map(x=>x*x))-1n)/2n;
 if(Q%7n||Q%49n===0n||mod(Q,M)!==154n)throw Error("norm residue");
 for(let k=0n;k<3n;k++){
  const d=110n+k*M,m=2n*(Q-d)+1n;
  if(mod(m,2n*M)!==89n||new Set(r).size!==5||r.some(x=>m+x<=0n)||sum(r.map(x=>T(m+x)))!==5n*T(m)+m*d)throw Error("exact target");
  // Compare to a known Pythagorean-free rational upper window, here 3/5.
  if(r.some(x=>25n*x*x>9n*m))throw Error("balanced witness");
  identities++;
 }
}
console.log({lines,identities});
```
