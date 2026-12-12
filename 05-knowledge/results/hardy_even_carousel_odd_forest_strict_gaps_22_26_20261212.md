# Strict nonmatching gaps at carousel orders 22, 24, and 26

2026-12-12 · Hardy. An independent finite certificate that also gives a strict support obstruction. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797053218906189) used binary Pfaffian counts through order 20; [Hadamard](https://github.com/eliottcassidy2000/math/commit/24ae4aa49530b52e5ebcca2dec4fe99bf669023e) subsequently announced an all-order rearrangement. The present proof uses neither that rearrangement nor tournament orientation enumeration.

At n=22,24,26 every extreme point of the row-balanced real skew box |Aᵢⱼ|≤1 whose zero support is not a perfect matching has squared operator norm **strictly below** 193.49, 230.78, 271.30 respectively. Each rational threshold is below (2 cot(π/n))². Combined with [the missing-perfect-matching collapse](https://github.com/eliottcassidy2000/math/commit/b543a937f621b00ee2b62871587c000889cfae6e), and the matching carousel attaining equality, this is a certificate of the exact maximum at these orders. For order ten, [our independent coefficient certificate](hardy_even_carousel_norm_order_ten_20261212.md) gives the strict-gap version ||A||²≤37 for nonmatching extreme points, strengthening the cutoff in the [independent order-ten proofs](https://github.com/eliottcassidy2000/math/commit/cbda25fbb8996bd8f25bd8c18027fafe7ec73618).

## The odd-forest Pfaffian count is an exact degree-and-path formula

Write E=n(n−2)/2−d for the number of nonzero unordered edges and z=n/2+d for the number of zero edges at an extreme point. The nonsaturated edges form a forest by the balanced cycle perturbation. Leaf elimination shows the vertex is integral, and every zero degree is odd. Set A to the number of adjacent pairs of zero edges, S to the number of three-edge zero stars, and P to the number of zero paths on four vertices.

The sum e₂ of squared principal four-by-four Pfaffians counts at least every four-set with an odd number of supported pairings. That number is exactly

    binom(n,4) − z binom(n−2,2) + binom(z,2) + (2n−7) A − 4 S − 2 P.      (1)

Indeed, on four vertices the all-odd-pairing indicator is one on empty missing sets, two adjacent missing edges, or a missing path, and zero on the other forest types. Inclusion–exclusion gives the number of empty four-sets as binom(n,4)−z binom(n−2,2)+A(n−3)+binom(z,2)−A−S−P. The number with exactly two adjacent edges is A(n−3)−3S−2P. Add the paths to obtain (1).

On the vertices of zero degree >1 write the degrees as 1+2a_i, so Σa_i=d. Then A=Σa_i(1+2a_i), S=Σ binom(1+2a_i,3), and P=4Σ_{ij a zero edge} a_i a_j. Orient the induced forest on these vertices away from a largest a_i=M in its component, and away from an arbitrary root in each other component. The edge sum is at most M(d−M) because each nonroot contributes at most M times its own a_i. Formula (1) therefore gives a lower bound by minimizing over just the integer partitions of d. The coarser zero-free estimate from Parmenides, used for the larger deficits in the replay, is

    binom(n,4) − z binom(n−2,2) + [binom(z,2)+3d(n−4)]/3.

For completeness a four-set with k≤3 missing edges contributes at least 1−k+binom(k,2)/3 to the zero-free indicator. Adjacent edge pairs are counted in n−3 sets and disjoint pairs in one, while A≥3d.

## The missing pairs improve the spectral side too

For a fixed zero forest, optimize first with balance dropped. In the bilinear polar formulation, each isolated missing pair can be made equal in direction and radius because its two vertices have identical outside neighborhoods. Collapse it to a weight-two position. After ordering the projective angles, the compressed skew matrix has entries ±√(w_iw_j) on allowed edges and zero on the others. Its nonzero spectrum is that of the expanded skew matrix obtained by duplicating the weight-two positions with identical external signs. The expanded matrix has exactly the same forest and E, so its e₂ still obeys the original support parity bound (1).

There are at most d high-degree vertices, and at most 4d vertices in non-pair components, since every degree-one vertex of those components attaches to a high-degree vertex. Thus the compressed dimension is at most n/2+2d. Let m=min(n/2, floor((n/2+2d)/2)); there are at most m positive squared singular scales, counted once per skew pair and padded with zeros. If the top scale is x≥t, the residual E−x is spread among at most m−1 scales. Cauchy gives

    e₂ ≤ x(E−x)+(m−2)(E−x)²/[2(m−1)]
        ≤ t(E−t)+(m−2)(E−t)²/[2(m−1)].

The last function is decreasing for x≥t>E/m. This is sharper than (E²−t²)/2 from the trace-only estimate. For n=22,d=1, for example, the integer lower bound is 5208 and the compressed upper bound is 5196.23394 at t=193.49. This closes the first case missed by the earlier parity test.

The rational comparisons below leave only d=1 at n=24 and n=26. The zero forest then has one four-vertex star and the rest pairs. The star center can be put first: moving one position cyclically from first to last is a sign switch and preserves the norm. The three leaves and the weight-two positions are separately interchangeable. Only binom(n/2+1,3) placements remain (286 and 364 respectively). Use the order-ten coefficient certificate: the weighted skew matrix is similar to the integer matrix C with allowed entry sgn(j−i) w_j. Trace powers of −C², divided by two, give power sums of the squared scales, then Newton identities give P(X). All coefficients of P(t+X) are positive in every placement, so it has no nonnegative real root. This is strict and uses only integer arithmetic. The replay verifies each rational t<4 cot²(π/n) using π<355/113 and alternating Taylor bounds on sine and cosine.

## Replay

```js
function parts(d,min=1){if(!d)return [[]];let a=[];for(let x=min;x<=d;x++)for(const r of parts(d-x,x))a.push([x,...r]);return a;}
function C(n,k){let p=1;for(let i=1;i<=k;i++)p=p*(n-i+1)/i;return p;}
function lower(n,d){const z=n/2+d;
 let lo=Infinity, witness;
 for(const a of parts(d)){const A=a.reduce((s,x)=>s+x*(2*x+1),0),
 S=a.reduce((s,x)=>s+C(1+2*x,3),0),M=a.at(-1),
 v=C(n,4)-z*C(n-2,2)+C(z,2)+(2*n-7)*A-4*S-8*M*(d-M);
 if(v<lo){lo=v;witness=a;}
 }
 return [lo,witness];
}
const exceptions=[];
for(const [n,T] of [[22,19349],[24,23078],[26,27130]]){
 const p=355n,q=113n*BigInt(n);
 const nc=720n*q**6n-360n*p**2n*q**4n+30n*p**4n*q**2n-p**6n;
 const ns=120n*p*q**4n-20n*p**3n*q**2n+p**5n;
 if(!(400n*nc**2n>BigInt(T)*(6n*q*ns)**2n))throw Error("cot lower bound");
 let coarse=0,rank=0,fail=[];
 for(let d=1,E=n*(n-2)/2-1;100*E>=T;d++,E--){
  const z=n/2+d,thirds=3*(C(n,4)-z*C(n-2,2))+C(z,2)+3*d*(n-4);
  if(20000*thirds>3*(10000*E*E-T*T)){coarse++;continue;}
  const [lo]=lower(n,d),m=Math.min(n/2,Math.floor((n/2+2*d)/2)),b=100*E-T;
  if(20000*(m-1)*lo>2*(m-1)*T*b+(m-2)*b*b){rank++;continue;}
  exceptions.push(n+":"+d);fail.push(d);
 }
 console.log({n,T,coarse,rank,fail});
}
if(exceptions.join(",")!=="24:1,26:1")throw Error("unexpected cases");


function arrangements(n,groups,visit){
 const pred=Array(n).fill(-1);
 for(const g of groups)for(let i=1;i<g.length;i++)pred[g[i]]=g[i-1];
 const path=[];
 function f(S){
  if(path.length===n){visit(path);return;}
  for(let i=0;i<n;i++)if(!(S>>i&1)&&(pred[i]<0||(S>>pred[i]&1))){
   path.push(i);f(S|1<<i);path.pop();
  }
 }
 if(pred[0]>=0)throw Error('anchor'); path.push(0); f(1);
}
function mul(A,B){
 return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
}
function choose(n,k){
 let a=1n;
 for(let i=0;i<k;i++)a=a*BigInt(n-i)/BigInt(i+1);
 return a;
}
for(const [order,T] of [[24,23078n],[26,27130n]]){
 const m0=(order-4)/2,n=4+m0,m=n>>1;
 const w=[1,1,1,1,...Array(m0).fill(2)], groups=[[1,2,3],Array.from({length:m0},(_,i)=>i+4)];
 const none=(a,b)=>a===0&&b>=1&&b<=3||b===0&&a>=1&&a<=3;
 let count=0,minima=Array(m+1).fill(null);
 arrangements(n,groups,P=>{
  const C=P.map((a,i)=>P.map((b,j)=>none(a,b)?0n:BigInt(Math.sign(j-i)*w[b])));
  const N=mul(C,C).map(r=>r.map(x=>-x));let B=N,p=[0n];
  for(let k=1;k<=m;k++){
   const tr=B.reduce((s,r,i)=>s+r[i],0n);
   if(tr%2n)throw Error("unpaired spectrum");
   p.push(tr/2n);if(k<m)B=mul(B,N);
  }
  const e=[1n],sg=k=>k&1?-1n:1n;
  for(let k=1;k<=m;k++){
   let u=0n;
   for(let j=1;j<=k;j++)u+=sg(j-1)*e[k-j]*p[j];
   if(u%BigInt(k))throw Error("nonintegral coefficient");
   e.push(u/BigInt(k));
  }
  for(let j=0;j<=m;j++){
   let u=0n;
   for(let k=0;k<=m-j;k++)
    u+=sg(k)*e[k]*choose(m-k,j)*T**BigInt(m-k-j)*100n**BigInt(k+j);
   if(u<=0n)throw Error([order,P,j,String(u)]);
   if(minima[j]===null||u<minima[j])minima[j]=u;
  }
  count++;
 });
 console.log({order,count,minima:minima.map(String)});
}
```
