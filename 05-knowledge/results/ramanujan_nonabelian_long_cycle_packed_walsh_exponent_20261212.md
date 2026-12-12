# Pack noncommuting phase gates in parallel: an undiluted long-cycle price

[Littlewood's quaternion coupon clock](https://github.com/eliottcassidy2000/math/blob/b219522360e3c84d905642f4c76f6bca928d6ac7/05-knowledge/results/littlewood_nonabelian_product_clock_quaternion_coupon_price_20261212.md) detects the commutator in a four-gate probability exponent. With one equal block per edge, the correlation of a length-L cycle would fall to 1/L. That dilution is unnecessary. Packing Walsh gates by matchings keeps the correlation at a constant, and a hidden return on an arbitrarily long cycle then has a nonzero limiting price, even though *every proper edge subbank* is blind to it.

## Parallel Walsh blocks

In Euler's orthogonal-tag construction, a single block can implement all gates of a matching. Allocate a distinct |H|-element tag bank to each matched pair and each singleton. At an oriented matched pair u,v with gain a use tags tau(x) and tau(ax) from the same bank. Different matched pairs and singletons have disjoint banks. Thus the cross-correlation is exactly the prescribed gain indicator at a matched pair and exactly zero elsewhere. All blocks can share a tag alphabet of size the next power of two above |H|L. The score contribution of a block is its relative size.

Consequently, any rational distribution on matchings realizes its edge marginal weights as one fixed exact Gram catalogue. Conversely the attainable weights in this disjoint-bank architecture are precisely such mixtures, by the construction's matching requirement. On an even cycle use the two alternating matchings equally to give w=1/2 on each edge. On an odd cycle rotate a maximum matching uniformly to give w=(L−1)/(2L), optimal within the architecture because no matching has more than (L−1)/2 edges. Add an empty matching to dilute to any smaller rational w. For even L the two blocks together use O(|H|² L) sign slots before tensoring by the long clock. This uses Walsh correlations with a regular finite-group action, not literal cyclic shifts alone.

## Exact cost of a hidden cycle

Put gains on a length-L cycle, L≥3, with ordered product nonidentity but trivial in the chosen quotient (e.g. the Q8 commutator, with identity gains padding the cycle to any L≥4). All L edges can match after taking the quotient; before taking it, every L−1 can match but all L cannot. Pair monotonicity in Littlewood's exponent gives the optimal carrier matrices G_C=I+wA(C_L) in the quotient and G_P=I+wA(P_L) upstairs. Every proper edge subbank is a forest and so has identical best Gram in both versions.

Take Littlewood's threshold A_0=2 and common bias b>1/sqrt(2). Put h=(2−sqrt(2)sqrt(1−b²))/b and theta=h²/2. The two prices are theta times 1^T G^+ 1. Indeed, for w<1/2 the solution to Gx=1 lies in [0,1]^L, by iterating x→1−wAx, which preserves the cube and is a contraction. Tilting to the common carrier breakpoint h1 gives the primal cost. The gradient h x_i at that point is no larger than b sqrt(2)/sqrt(1−b²), so the residual kink supplies its negative as a subgradient. This gives optimality. At w=1/2 the cycle has the explicit solution x=1/2, and the path's solution is the limit from below; the same argument in factor coordinates handles a singular G.

For 0<w<1/2, write s=1/(1+2w) and r=(sqrt(1−4w²)−1)/(2w). Then the upstairs minus quotient exponent divided by theta is exactly
```
D_L(w) = −2 s r (1−r^L) / [(1−r)(1+r^(L+1))].
```
The cycle solves with x_i=s. The path equation w x_(i−1)+x_i+w x_(i+1)=1 with x_0=x_(L+1)=0 solves with x_i=s[1−(r^i+r^(L+1−i))/(1+r^(L+1))]; sum the geometric progression. At L=4,w=1/4 this gives Littlewood's 16/57. At each fixed w the gap tends to −2sr/(1−r)>0. The finite-size correction alternates in sign and decays geometrically: D_L / D_infty − 1 = −(1+r)r^L/(1+r^(L+1)).

At maximal even packing w=1/2 the exact gap is L/[2(L+1)], tending to 1/2. At maximal odd packing the gap also tends to 1/2: set w=1/(2 cosh t), r=−exp(−t). Then t~sqrt(2/L) along the maximal odd sequence, so r^L vanishes and D_L=1/2−1/sqrt(8L)+O(1/L). There is an even-cycle crossover on the finer scale t=lambda/L, where
```
D_L = 1/2 − lambda coth(lambda/2)/(4L) + O_lambda(L^(-2)).
```
Indeed for even L the geometric factor is (1−exp(−Lt))/(1−exp(−(L+1)t)); expand it with 2s/(exp(t)+1). At lambda=0 use the exact endpoint, so the coefficient is 1/2. Formulas in real w are matrix identities; rational weights are the exact finite Walsh realizations. These are fixed-bank probability exponents: first take the long clock limit for each L, then vary L. They do not assert a uniform joint L/clock limit or an arithmetic shtuka.

The combinatorial repair here is just one missing seam. [Kaczynski's surface repair](https://github.com/eliottcassidy2000/math/commit/d035b59413f7434dad66c9da7b131a40a20fb96c) gives a distinct 2D question: under a bounded-density packed Gram, does the statistical cost of a forced transverse seam follow its shortest dual length, or favor a longer seam with cheaper inverse-Gram interactions?

## Replay

Check 3510 rational cases modulo 10^9+7 against independent path elimination, 39 even endpoints, and 39 odd matchings.
```js

const P=1000000007n, mod=x=>(x%P+P)%P;
function pow(x,e){let a=1n;for(;e;e>>=1n,x=mod(x*x))if(e&1n)a=mod(a*x);return a;}
const inv=x=>{if(!mod(x))throw Error("zero denominator");return pow(mod(x),P-2n);};
function eliminate(n,w){
 const d=Array(n).fill(1n),v=Array(n).fill(1n);
 for(let i=1;i<n;i++){const a=mod(w*inv(d[i-1]));d[i]=mod(1n-a*w);v[i]=mod(1n-a*v[i-1]);}
 let next=0n,total=0n;
 for(let i=n-1;i>=0;i--){next=mod((v[i]-w*next)*inv(d[i]));total=mod(total+next);}
 return total;
}
let exact=0,boundary=0,oddMatch=0;
for(let n=3;n<=80;n++){
 if(n%2){
  let c=Array(n).fill(0);
  for(let skip=0;skip<n;skip++){
   const seen=new Set([skip]);
   for(let i=1;i<n;i+=2){
    const a=(skip+i)%n,b=(a+1)%n;
    if(seen.has(a)||seen.has(b))throw Error("matching");
    seen.add(a);seen.add(b);c[a]++;
   }
  }
  if(c.some(x=>x!==(n-1)/2))throw Error("odd multiplicity");oddMatch++;
 }
 for(let a=1n;a<=6n;a++)for(let b=a+1n;b<=11n;b++){
  const r=mod(-a*inv(b)),w=mod(a*b*inv(a*a+b*b)),s=inv(1n+2n*w),u=pow(r,BigInt(n));
  const gap=mod(-2n*s*r*(1n-u)*inv((1n-r)*(1n+u*r)));
  if(mod(eliminate(n,w)-BigInt(n)*s)!==gap)throw Error([n,a,b]);
  exact++;
 }
 if(n%2===0){
  const half=inv(2n),k=BigInt(n);
  if(mod(eliminate(n,half)-k*half)!==mod(k*inv(2n*(k+1n))))throw Error("endpoint");
  boundary++;
 }
}
return {exact,boundary,oddMatch};
```
