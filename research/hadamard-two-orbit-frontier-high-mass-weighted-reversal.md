# The two-orbit frontier becomes fully visible to weighted sums at high mass

Use the finite cyclic model of [the mass-two frontier](https://github.com/eliottcassidy2000/math/blob/1e1a01137d28a0f2b6b9d4bbae046dfbec69f958/research/riemann-arithmetic-tensor-two-orbit-leakage-linear-frontier.md). Let p=4r+3>=7 be prime. Take the two square-coset orbits, and omit characters of absolute indices 1 and 2 in opposite orbits. For an integral measure of mass m, minimize the two sums of negative log moduli over the retained characters. Exclude a one-point measure. This is a finite harmonic model only.

**Theorem (every integer m>=2).** The whole Pareto frontier has exactly (p+1)/4 points, all one-outliers (m−1)δ0+δd, with r+1<=d<=2r+1 up to sign and translation. At m>=11 every point is a **unique budget vector minimizing some strictly positive weighting** of the two costs. This reverses the mass-two behavior: at mass two a positive weighting can expose only the endpoints.

## 1. Rule out every support of size three or more

Put t_j=1−cos(2πj/p), z=(m−1)/m² and u=(2m−3)/m². For integer masses x_i and pair count P=Σ_{i<j}x_i x_j, write V_k=Σ_{i<j}x_i x_j t_{k(j−i)}. The squared modulus is 1−2V_k/m². Thus each retained edge costs f(V_k/m²), where f(v)=−log(1−2v)/2 (take +∞ at the endpoint). It is convex and f(v)>=v.

For every nonzero difference, each complete orbit contains one index from each sign-pair, so that the sum of t over a full orbit is p/2. Removing one character subtracts at most 2. If there are at least three occupied sites, P>=2m−3 by moving weight to the largest site until the other two have mass one. Each orbit therefore costs at least u(p−4)/2.

For a one-outlier, convexity gives f(z t_j)<=t_j f(2z)/2; so either orbit costs at most (p/8)[−log(1−4z)]. For p>=11 and m>=12, the lower bound is strictly greater than this upper bound: u/z >=21/11, (p−4)/p>=7/11, and at x=4z<=11/36,
```
−log(1−x)/x <= 1 + x/2 + x²/[3(1−x)]
             <= 1 + 11/72 + 121/2700 < 147/121.
```
Hence even the worst one-outlier is strictly cheaper on both axes than every measure with three or more sites. A two-site split of masses a,m−a loses at least as much as the one-outlier at the same separation because a(m−a)>=m−1.

For p=7 a stronger bound works already for m>=5. Write a=t_1,b=t_2,c=t_3. Any 3+ site measure costs at least −log(1−(a+b)u) on either orbit by Jensen over its two retained edges. The one-outlier at d=2 has larger axis f(az)+f(cz). To compare, set K=7(a+b)/4, use u>=7z/4 and z<=4/25. The difference (1−2az)(1−2cz)−(1−Kz)² equals z[2(K−a−c)+(4ac−K²)z]>0 (use .376<a<.377, 1.222<b<1.223, 1.900<c<1.902). This proves domination by d=2. For m=3,4, the 175 remaining vectors pass the rational interval replay below, independently verifying the same seven-clock answer as [Weil's all-mass argument](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md).

## The remaining small masses for all larger primes

Put n=(p−3)/2. Jensen improves the multisite lower bound to
```
B_{p,m}=−(p−3)/4 log(1−2u(p−4)/(p−3)).
```
For a one-outlier the full-orbit cost is exactly
```
C_{p,m} = (p log m − log((m−1)^p+1))/2
        < (p/2) log(m/(m−1)).
```
The equality follows by evaluating the cyclotomic product at −(m−1) and pairing sign-conjugates. The quotient B_{p,m}/p increases with p: both the prefactor and the positive logarithm increase. It therefore suffices to check B_{11,m}>(11/2)log(m/(m−1)) for m=4,...,11, and B_{19,3}>(19/2)log(3/2) for m=3. These nine strict comparisons use integer powers only. At the sole remaining p=11,m=3 case, integer interval products check all 165 reduced three-site support choices; each is dominated on both budgets by some one-outlier. Mass two has only one-outlier splits. Together these cover the full prime and integer-mass ranges.

## 2. The budget curve changes curvature

The total full-orbit cost C_{p,m} is independent of the one-outlier distance: multiplication by d just permutes the sign-pairs. For s=4z the two retained costs are
```
C_{p,m} + (1/2) log(1−s T),
C_{p,m} + (1/2) log(1−4s T(1−T)),
T = sin²(πd/p).
```
The removed character indices have centered sizes d and |2d|_p. If d<=r, the distance r+1 improves both. On r+1<=d<=2r+1 the first cost strictly decreases and the second increases, proving the frontier claim.

Let X=−log(1−s T), Y=−log(1−4s T(1−T)), and U=2T−1. On the tradeoff range (0<U<1), the slope is
```
dY/dX = −4 U(A−sU/2)/(1−s+s U²),    A=1−s/2.
```
Its derivative has the negative of the sign of
```
H(U)=A(1−s−s U²)−sU(1−s).
```
At m>=11, s<=40/121 and H is decreasing on [0,1], with H(1)=1−7s/2+2s²>0. Thus Y(X) is strictly concave with negative slope. At any selected interior distance choose positive weights to cancel that slope; the tangent gives a unique maximum of weighted savings, hence a unique minimum of weighted retained cost. At endpoints choose an appropriate positive slope strictly outside the interior range. At m=2, s=1 gives H(U)<0, so the same graph is strictly convex, and interior distances cannot win a positive weighting.

As p and m both tend to infinity, the equal-weight best distance divided by p tends to arcsin(sqrt(5/8))/π, from maximizing the uniform leading expression T+4T(1−T) over T in [1/2,1]. At mass two the limiting scalar choice is 1/4 instead. This is a mass-dependent geometry of the budget curve, not a comparison theorem for actual primes.

## Seven-clock small remainder (integer interval replay)
The three t_j are the roots of 8t³−28t²+28t−7. Bracketing each with rational endpoints certifies the products of squared moduli without floating point.
```js

const Q=1000000000n,lo=[0n,376510198n,1222520933n,1900968867n], hi=lo.map((v,i)=>i?v+1n:v);
const poly=x=>8n*x*x*x-28n*x*x*Q+28n*x*Q*Q-7n*Q**3n;
for(let i=1;i<=3;i++)if(poly(lo[i])*poly(hi[i])>=0)throw Error("root box");
const cut=(m,rows)=>{
 let q=BigInt(m*m)*Q;
 return [[2,4],[3,6]].map(ks=>{
   const f=ks.map(k=>{let l=q,u=q;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let d=k*(j-i)%7,t=BigInt(2*rows[i]*rows[j]);d=Math.min(d,7-d);l-=t*hi[d];u-=t*lo[d];}return [l<0n?0n:l,u];});
   return [f[0][0]*f[1][0],f[0][1]*f[1][1]];
 });
};
const small=[];
for(let m of [3,4]){
 const s=cut(m,[m-1,0,1,0,0,0,0]),t=cut(m,[m-1,0,0,1,0,0,0]);
 let cnt=0;const x=Array(7).fill(0);
 function g(i,n){
  if(i<6){for(let r=0;r<=n;r++){x[i]=r;g(i+1,n-r);}return;}
  x[6]=n;if(x.filter(r=>r>0).length<3)return;cnt++;
  const u=cut(m,x);if(![s,t].some(p=>p.every(([l],j)=>l>u[j][1])))throw Error("undominated: "+x);
 }g(0,m);small.push([m,cnt]);
}
console.log(small);
```


## Eleven-clock remainder and Jensen comparisons
The five cosine brackets are checked by the Dirichlet-kernel polynomial 1+2Σ_{k=1}^5 cos(kθ)=0. Substitution cos(θ)=1−t and the Chebyshev recursion make the interval audit entirely integer-based.
```js

let cnt=0;
const Q=1000000000n, lo=[0n,158746467n,584584986n,1142314838n,1654860733n,1959492973n],hi=lo.map((v,i)=>i?v+1n:v);
function poly(t){let y=Q-t,A=1n,B=y,S=Q**5n+2n*B*Q**4n;for(let j=2;j<=5;j++){[A,B]=[B,2n*y*B-Q*Q*A];S+=2n*B*Q**BigInt(5-j);}return S;}
for(let i=1;i<=5;i++)if(poly(lo[i])*poly(hi[i])>=0)throw Error("root");
function cut(x){
 return [1,2].map(drop=>{let Y=1n,Z=1n;
 for(let k=1;k<=5;k++)if(k!==drop){let a=9n*Q,b=a;
  for(let i=0;i<=10;i++)for(let j=i+1;j<=10;j++)if(x[i]&&x[j]){let d=k*(j-i)%11;d=Math.min(d,11-d);let s=2n*BigInt(x[i]*x[j]);a-=s*hi[d];b-=s*lo[d];}
 Y*=a<0n?0n:a;Z*=b;}
 return [Y,Z];});
}
const A=[1,2,3,4,5].map(d=>{let t=new Array(11).fill(0);t[0]=2;t[d]=1;return cut(t);});
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)for(let k=j+1;k<11;k++){let x=new Array(11).fill(0);x[i]=x[j]=x[k]=1;let v=cut(x);
if(!A.some(a=>a.every(([l],d)=>l>v[d][1])))throw Error([i,j,k]);cnt++;}
for(let [p0,m0] of [[11,4],[11,5],[11,6],[11,7],[11,8],[11,9],[11,10],[11,11],[19,3]]){
 const p=BigInt(p0),m=BigInt(m0),den=(p-3n)*m*m,num=den-2n*(2n*m-3n)*(p-4n);
 if(!(num**(p-3n)*m**(2n*p)<den**(p-3n)*(m-1n)**(2n*p)))throw Error("comparison");
}

console.log(cnt);
```


## Exact equal-weight selector, no scan over distances
For m>=4 put s=4(m−1)/m². Equal-weight minimization is exactly minimization of
```
F_s(T) = (1−sT)(1−4sT(1−T)),     T=sin²(πd/p).
```
Its derivative is −s[5−8(1+s)T+12sT²]. The bracket is positive at T=1/2 and nonpositive at T=1 (s<=3/4). It has exactly one root strictly between 1/2 and 1; any second root is >=1. Therefore the optimum is found by comparing at most the two neighboring distances bracketing
```
(p/π) arcsin sqrt(T_*(s)),      T_*(s) = 5/[4(1+s)+sqrt(16(1+s)²−60s)],
```
clamped to the admissible interval [r+1,2r+1]. The expression is the rationalized smaller root, so it directly tends to 5/8 as s tends to zero. This selects the equal-weight optimum even at masses 4–10, where other weightings can miss interior points. No exact discrete distance search is required.
