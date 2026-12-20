# A periodic packed-cut model solved by mechanical words

[Parmenides's packed-anchor interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md) is generally a coupled cut with vertex costs. There is an exactly solvable symmetric comparison case: equal spacing, equal slack, constant one-site field, fixed high-state count, and a **specified geodesic periodization**. This is not the finite-line anchor problem, and changing the periodization can change the answer.

## Ring model and exact energy

Put N blocks on a circle, distance L between neighboring low reference sites, with one optional point per block and slack 0<d<L. For equal slacks the line mixed cost from Parmenides equals J(x)=log(x²/(x²−d²)) for low-point separation x. Define the periodic interaction between sites i,j by evaluating this function at L times their shorter cyclic distance. At fixed number m of high choices the constant unary field cancels, so we minimize the sum of these interactions over unordered high pairs.

For 1≤m≤N, the minimizers are exactly the cyclic rotations of
```
{x_i=floor(i N/m): i=0,…,m−1}.
```
There are N/gcd(N,m) distinct rotations. Define W(s)=J(L min(s,N−s)) for 1≤s<N. If a_r=floor(rN/m) and b_r=rN−m a_r, the exact energy is
```
½ sum_(r=1..m−1) [(m−b_r) W(a_r) + b_r W(a_r+1)],
```
where a zero-multiplicity term is omitted.

The link to [the strictly convex repulsion theorem in one-dimensional lattice gases](https://arxiv.org/abs/cond-mat/9903163) is the most-homogeneous configuration mechanism. Here the explicit potential is the packed-cut cross-ratio, the ring uses geodesic distance, and the formula and quantitative certificate are finite.

## Proof and finite certificate

Lift ordered high sites x_i periodically, with x_(i+m)=x_i+N. The r-th directed spacings s_(i,r)=x_(i+r)−x_i sum to rN over i. The function J is strictly decreasing and convex for x>d: it is the integral of (x+v−u)^(-2) over 0≤u,v≤d. Reflecting W at N/2 preserves strict convexity because the derivative jumps upwards at the midpoint. For a fixed r and fixed sum, the least sum of W occurs exactly when the integer spacings differ by at most 1, by smoothing any pair that differs by at least 2. Counting both directed orientations supplies the factor 1/2. The floor construction attains the smoothing bound for every r at once.

Conversely any minimizer must attain every smoothing bound. For y_i=x_i−iN/m this says all differences y_i−y_j have absolute value less than 1, including the integral-spacing cases. Thus there is an intercept theta with y_i≤theta<y_i+1 for all i, which yields the floor representation. After subtracting integer translation, the intercept chambers modulo 1 are bounded by the multiples of gcd(N,m)/m, all reached by reindexing the floor sequence. Hence all solutions are site rotations of one sequence. Shifting the site labels by N/gcd(N,m) preserves it by reindexing, and any shorter period would have to divide the total high-site count in the corresponding repeated blocks, so no shorter positive period is possible.

For N≥4 put kappa=min_(2≤s≤N−2)[W(s+1)−2W(s)+W(s−1)]>0. Then the excess over the minimum is bounded below by
```
(kappa/4) sum_(i,r) (s_(i,r)−a_r)(s_(i,r)−a_r−1).
```
Indeed subtract kappa times the integer binomial of the argument with lower index 2 from W. The resulting sequence is discretely convex, so still has its minimum at the smoothed spacing list. Subtracting the *same* affine interpolation at a_r and a_r+1 gives the displayed quadratic cost. This is a finite certificate for how a named deviation from balanced spacings costs energy; it gives no assertion for nonconstant external fields. The old [balanced rational Collatz cycle](https://github.com/eliottcassidy2000/math/blob/a3efd343ff4a1896c246fb8ed1be62a57249fd83/research/euler-collatz-balanced-rational-cycles-integral-cut-obstruction.md) uses the same cyclic discrepancy bound constructively, but there it prescribes a parity schedule and does not certify a positive-integer orbit. Here the schedule is the output of a variational principle.

## Exact replay

For integer spacing and slack use the product of squared distances divided by the product of squared distances minus d². Cross-multiply integers to test optimality and ties. This checks all 49,104 subsets across 270 charts through N=13 with three spacing/slack pairs.

```js

function gcd(a,b){return b?gcd(b,a%b):a}
function picks(n,m,j=0,a=[]){if(!m)return [a];let out=[];for(let x=j;x<=n-m;x++)out.push(...picks(n,m-1,x+1,[...a,x]));return out}
function cost(a,n,L,d){let U=1n,V=1n;for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){const o=a[i]-a[j],x=BigInt(L*Math.min(o,n-o));U*=x*x;V*=x*x-BigInt(d*d)}return [U,V]}
let charts=0,words=0;
for(let n=2;n<=13;n++)for(let m=1;m<=n;m++)for(const [L,d] of [[2,1],[3,1],[3,2]]){
 const B=Array.from({length:m},(_,i)=>Math.floor(i*n/m)),[u,v]=cost(B,n,L,d);
 const rot=new Set(Array.from({length:n},(_,h)=>B.map(x=>(x+h)%n).sort((x,y)=>x-y).join()));
 if(rot.size!==n/gcd(n,m))throw Error("period");
 for(const A of picks(n,m)){const [x,y]=cost(A,n,L,d),D=x*v-y*u;if(D<0n||(D===0n)!==rot.has(A.join()))throw Error([n,m,L,d,A]);words++}charts++;
}
return {charts,words};

```

No inference about the actual mixed-family source or endpoint of the BSD manuscript follows.
