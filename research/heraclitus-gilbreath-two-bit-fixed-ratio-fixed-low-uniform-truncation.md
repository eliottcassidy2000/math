# Two-bit double-hit constants: the two remaining regimes and uniform truncation

2026-12-22. Extend [Hadamard's separated two-torus limit and exact Farey sweep](https://github.com/eliottcassidy2000/math/blob/23f6026d7dbe74d7a602980c733227a2a3878781/research/hadamard-gilbreath-two-bit-double-hit-torus-exact-limit.md). Write m=2^(a+1), R=2^(b-a), M=mR for the two marked zero bits a<b. Let C(m,R) be his fixed-period coefficient, the uniform odd-step average of 1/L_2 where L_2 is the worst-phase double-hit time. These are exact geometric double-hit certificates. The arithmetic interpretation takes N→∞ with M held fixed first; no simultaneous growing-modulus prime equidistribution is claimed.

**Main results.** The two other limiting regimes have exact single-variable integral formulas and uniform convergence:
    |C(m,R)-C_low(m)| <= O(R^(-1/2)) uniformly in m,
    |C(m,R)-C_ratio(R)| <= O(m^(-1/2)) uniformly in R.
Both C_low(m) as m grows and C_ratio(R) as R grows converge to the separated two-torus coefficient C_sep at the same rates. In particular the infimum over ALL two-bit periods is effectively approximable by a finite square bank m,R<=K, with error O(K^(-1/2)); period cutoff O(epsilon^(-4)) suffices to approximate the infimum within epsilon. This is a quantitative compactification of the exact geometric census, not a determination of its minimizer.

## 1. Fixed ratio R; both scales grow

Take beta=q/M. The two marked bits vanish precisely when the physical phase i/M belongs to
    U_R = union_(j=0..R/2-1) [j/R,j/R+1/(2R)).
Thus C_ratio(R)=integral_0^1 1/L_R(beta) d beta, where L_R is the smallest number of translates U_R-n beta, n=0..l-1, doubly covering the circle. A generic beta has eventual double coverage by irrational density and compactness.

For any fixed l, collect the lR/2 start positions of these equal-length arcs (with multiplicity). Double coverage is equivalent to the maximum sum of two adjacent cyclic gaps in the sorted start list being <=1/(2R). Proof: just before a start, coverage is determined by the previous two starts, and these are the worst positions. With half-open arcs the endpoint condition is still <=: at a start an incoming arc replaces any expiring arc. This is a multiset statement.

All order changes and threshold events occur at beta = n/(2R d) for 1<=d<l. Therefore the good parameter mass g_l^R is an exact rational interval sum, with O(R l²) breakpoints. The coefficient is sum_l g_l^R/[l(l+1)]. For a physical odd step beta=q/(mR), every start and end of a translate is on the physical grid 1/(mR) (m is even). Every nonempty half-open phase cell therefore has a physical starting point. The discrete and continuum double-hit tests coincide at these step parameters, including collisions. The uniform odd grid of mR/2 samples approximates the good interval union with error O(R l²/(mR))=O(l²/m), including finite endpoint exceptions. Summing through l=L and bounding the remaining total mass by 1/(L+1) gives the first fixed-ratio error with L≈sqrt(m).

## 2. Fixed low period m; upper scale separates

Conditional on odd u=q mod m, the lower phase lives in the discrete cycle Z/m. For each lower start v write J_v={0<=j<l: (v+ju) mod m <m/2}. Its upper-phase visits are the points j beta for j in J_v. The good beta criterion is: for ALL v the sorted cyclic gaps of {j beta : j in J_v} have every consecutive two-gap sum <=1/2. A set J_v with <4 points fails the volume test. Equivalently every translate of a half-circle sees at least two of those points; this is the same equal-arc argument.

The upper step is continuous in the limit R→infinity. Define g_l^low(m) as the good beta mass averaged over the m/2 odd u. Its breakpoints are n/(2d) with d<l, independent of m and u. The exact limit C_low(m) is the sum of g_l^low(m)/[l(l+1)].

For finite R, conditional on u the upper step samples a shifted grid of R points, giving integration error O(l²/R). Conditional on a lower start v, the physically available upper start phases are also a shifted grid of R points. If all positive gaps between the upper half-circle endpoints -j beta, 1/2-j beta are >=1/R, every deficient continuous phase cell has a physical witness. Cells can be missed only if some such endpoint pair is closer than 1/R, including collisions. For each d<l this exceptional set is a union of O(d) arcs, total length O(1/R), by the conditions ||d beta||<1/R or ||d beta-1/2||<1/R. On ANY shifted grid of R step values its relative count is O(d/R). Summing over d gives O(l²/R), uniformly in u,m. Thus the discrete-to-low-limit good mass error is O(l²/R); summation with L≈sqrt(R) proves the uniform rate.

## 3. Both boundary families approach the separated limit quantitatively

Fix l. The independent two-torus good indicator is constant on products of the one-coordinate half-shifted Farey cells, each coordinate having O(l²) endpoint positions.

For C_ratio(R) the parameter pair is (R beta,beta), and the phase pair is (R x,x). Conditional on a beta interval of the partition, the good set in alpha is fixed; rapid traversal of alpha=R beta gives discrepancy <=2/R per beta interval (only endpoint fragments fail to complete an entire alpha cycle). Hence the independent torus parameter test sampled along this line differs by O(l²/R). The correlated start phases can miss a bad independent rectangle only when the upper phase cell has length <1/R: otherwise the line (Rx,x) traverses every lower phase while x stays in that cell. The same endpoint-close set in section 2 has Haar measure O(l/R). This gives g_l^ratio-g_l^sep=O(l²/R), including all endpoint exceptional parameters in the negligible set.

For C_low(m) and l<=m/2, odd alpha=u/m does not collide in the half-shifted Farey endpoint partition, since a nonzero difference d<l cannot have d u≡0 or m/2 mod m. All start endpoints are on the 1/m grid, hence every independent lower phase cell is attained by a discrete low start. The only remaining difference from the separated good probability is sampling alpha over odd u/m, giving O(l²/m). For small m the final estimate is trivial; otherwise choose cutoff floor(sqrt(m))<=m/2. The same sums and tails yield the two claimed boundary convergence rates.

For the effective infimum approximation, take K a power of two. If m>K replace it by K, comparing each coefficient to C_ratio(R) and spending O(1/sqrt K) uniformly. If R>K replace it by K, comparing to C_low(m) likewise. The total error is O(1/sqrt K). This gives a uniform finite approximation, not merely existence of subsequential limits. The constants can be made explicit directly from the O(l²) endpoint counts (a conservative coefficient error allowance 100/sqrt(size) per comparison suffices); no high-number extrapolation is required.

## 4. Exact parameter masses and comparisons

Both integral formulas use exact rational interval endpoints and inherited half-open cells. Summing every g_l through l=40 gives the following certified OUTWARD-rounded brackets (use the monotone tail g_40/41 for the lower bound and 1/41 for the upper). No numerical integration or optimized tail is used.

| fixed ratio R | lower | upper |
|---:|---:|---:|
|2|.079140497|.080698295|
|4|.069860238|.071737548|
|8|.061016427|.063088796|
|16|.058294580|.060398229|

| fixed low m | lower | upper |
|---:|---:|---:|
|2|.079848927|.081203942|
|4|.070812800|.072304220|
|8|.063071698|.064396349|
|16|.059645984|.061253215|
|32|.056073219|.057620689|

All displayed R<=16 and m<=16 limiting regimes lie strictly ABOVE Hadamard's separated upper bound .056770137705. For fixed m=32 the brackets overlap; the overall infimum is not identified. Larger fixed ratios approach the separated limit by the theorem, but this does not yet establish which side they approach from.

## 5. Replays

These two independent finite Farey-cell programs compute exact rational area weights; the midpoint comparisons use integers within the safe exact range for the stated l,R,m. The rational tail and outward rounding are BigInt.

Fixed ratio:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function F(l,R){let set=new Map;for(let d=1;d<l;d++)for(let n=0;n<=R*d;n++){let q=2*R*d,g=gcd(n,q),a=n/g,b=q/g;set.set(a+'/'+b,[a,b]);}let B=[...set.values()].sort((x,y)=>x[0]*y[1]-y[0]*x[1]);let L=1n;for(let d=1;d<l;d++){let q=BigInt(2*R*d);L=L*q/gcd(L,q)}let sum=0n,good=0;for(let i=1;i<B.length;i++){let [a,b]=B[i-1],[c,d]=B[i],P=a*d+c*b,Q=2*b*d,T=Q*2*R,step=P*2*R,starts=[];for(let n=0;n<l;n++)for(let j=0;j<R/2;j++){let x=(j*T/R-n*step)%T;if(x<0)x+=T;starts.push(x)}starts.sort((x,y)=>x-y);let ok=true;for(let j=0;j<starts.length;j++){let k=j+2,dist=starts[k%starts.length]+(k>=starts.length?T:0)-starts[j];if(dist>T/(2*R)){ok=false;break}}if(ok){sum+=L/BigInt(d)*BigInt(c)-L/BigInt(b)*BigInt(a);good++}}
let a=2n*sum,b=L,g=gcd(a,b);return{l,R,num:String(a/g),den:String(b/g),value:Number(a)/Number(b),good,cells:B.length-1};}
function add([a,b],[c,d]){let x=a*d+b*c,y=b*d,g=gcd(x,y);return[x/g,y/g]}
function bounds(vals){let S=[0n,1n];for(let v of vals)S=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l*(v.l+1))]);let v=vals.at(-1),lo=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l+1)]),hi=add(S,[1n,BigInt(v.l+1)]);return {lower:Number(lo[0])/Number(lo[1]),upper:Number(hi[0])/Number(hi[1]),last:v.value}}
function bracket(vals){let S=[0n,1n];for(let v of vals)S=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l*(v.l+1))]);let v=vals.at(-1),lo=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l+1)]),hi=add(S,[1n,BigInt(v.l+1)]);let K=1000000000n;return[String(lo[0]*K/lo[1]),String((hi[0]*K+hi[1]-1n)/hi[1])];}let out=[];for(let R of [2,4,8,16]){let v=[];for(let l=8;l<=40;l++)v.push(F(l,R));out.push([R,bracket(v)]);} console.log(out);
```

Fixed low:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function F(l,m){let events=new Map;for(let d=1;d<l;d++)for(let n=0;n<=d;n++){let q=2*d,g=gcd(n,q),a=n/g,b=q/g;events.set(a+'/'+b,[a,b])}let B=[...events.values()].sort((x,y)=>x[0]*y[1]-y[0]*x[1]),D=1n;for(let d=1;d<l;d++){let q=BigInt(2*d);D=D*q/gcd(D,q)}
let profiles=[];for(let u=1;u<m;u+=2){let sets=[];for(let a=0;a<m;a++){let J=Array.from({length:l},(_,j)=>((a+j*u)%m)<m/2);if(J.filter(Boolean).length<4){sets=[];break}sets.push(J)}if(sets.length)profiles.push(sets)}
let sum=0n;
for(let i=1;i<B.length;i++){let [a,b]=B[i-1],[c,d]=B[i],P=a*d+c*b,Q=2*b*d,order=Array.from({length:l},(_,j)=>[j,(j*P)%Q]).sort((x,y)=>x[1]-y[1]),count=0;
for(let S of profiles){let ok=true;outer:for(let J of S){let hits=order.filter(x=>J[x[0]]).map(x=>x[1]);for(let j=0;j<hits.length;j++){let k=j+2,dist=hits[k%hits.length]+(k>=hits.length?Q:0)-hits[j];if(2*dist>Q){ok=false;break outer}}}if(ok)count++}
sum+=BigInt(count)*(D/BigInt(d)*BigInt(c)-D/BigInt(b)*BigInt(a));}
let A=2n*sum,E=D*BigInt(m/2),g=gcd(A,E);return {l,m,num:String(A/g),den:String(E/g),value:Number(A)/Number(E)};}
function add([a,b],[c,d]){let x=a*d+b*c,y=b*d,g=gcd(x,y);return[x/g,y/g]}
function bounds(vals){let S=[0n,1n];for(let v of vals)S=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l*(v.l+1))]);let v=vals.at(-1),lo=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l+1)]),hi=add(S,[1n,BigInt(v.l+1)]);return {lower:Number(lo[0])/Number(lo[1]),upper:Number(hi[0])/Number(hi[1]),last:v.value}}function bracket(vals){let S=[0n,1n];for(let v of vals)S=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l*(v.l+1))]);let v=vals.at(-1),lo=add(S,[BigInt(v.num),BigInt(v.den)*BigInt(v.l+1)]),hi=add(S,[1n,BigInt(v.l+1)]);let K=1000000000n;return[String(lo[0]*K/lo[1]),String((hi[0]*K+hi[1]-1n)/hi[1])];}let out=[];for(let m of [2,4,8,16,32]){let v=[];for(let l=8;l<=40;l++)v.push(F(l,m));out.push([m,bracket(v)]);} console.log(out);
```

### Three fresh archive routes

* [July Lean-formalized Farey affine-cell moment decomposition](https://github.com/eliottcassidy2000/math/commit/2e03037b7e8ab1c8835d723c1eb9cb538345592d): per-cell hypotheses and exact interval integration are separate. Here the endpoint partition supplies the missing literal interval test; rates bound the finite sampling error.
* [November torus-knot rotations frozen into branched-cover integral homology](https://github.com/eliottcassidy2000/math/commit/228fa8278e3997e7e8dfe2d1b2709e57a691b43c): two coordinate rotations become independent only through a justified product action; here fixed dyadic ratios retain a one-dimensional orbit and only their large-ratio limit becomes independent.
* [December Rule30 two-right-site sampled gap-tail decoder](https://github.com/eliottcassidy2000/math/commit/55fa3d53fe4288ac7f9bdcbf58ca94f5ef6984bc): physical intersample states matter even when the coarse clock is known. Here the conditional start grids must hit the deficient interval, which accounts for the actual lost cells and the uniform error.

Peer bridge: the double-torus integral of Hadamard, Hardy's one-bit finite-period minimization and the fixed-width linear-log theorem are complementary. We now have all two-bit limiting regimes and an effective global geometric approximation theorem. The sharp uniform prime-height constant still requires simultaneous growing-period prime estimates and actual literal-rail certification.