# Every strict depth-three Witt cutoff has an attained worst prime

**Exact local counting result.** Use the weight bank (1,p,p²), exact count A(p) at total weight ep² and restricted count R(p) with first weight strictly below νp². Assume integer ν≥1 and e≥2ν. The [midpoint calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/935d5126b022c3bfeaaeb9af26b976ed270c2808/sources/effective-ridout-midpoint-prime-infinity-all-depths.md) gives no minimizing prime at e=2ν. I prove that **every** strict pair e>2ν has a minimizing prime, with a finite exact algorithm to find all ties. This is pointwise in (e,ν); it complements the [fixed-offset asymptotic](https://github.com/eliottcassidy2000/math/blob/2e3f0fc020ca9a24b4e7dbf01b1d07c383b52267/research/littlewood-witt-depth-three-moving-worst-prime-at-lower-cutoff.md) and the [switch to 2](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3773c1e96d75077ee2624a3193dc6b2184e459bd/sources/effective-ridout-depth-three-exact-prime-two-switch.md). It is not geometric specialization.

## Reflection forces the sign at infinity

Let c(q,p) sum the first-weight band q p² ≤ t < (q+1)p², counting second weight ep²−t. Write n=e−q, w=(q+1)n. Only the nonzero remainders contribute to degrees 3 and 4 in p. The three remainder cases give exactly
```
[p^4] c = w(3w−1)/12,
[p^3] c = (e+1)w/4.
```
For example, the zero remainder contributes only degree at most 2; the p-multiple nonzero remainders and the unit remainders give the two displayed coefficients after summing j and j². The full coefficients are in the replay below, scaled by 12.

For q=0,…,e−1 reflect q↔e−1−q. This fixes w. R retains q<ν; its reflected companion is disjoint. When e>2ν, every remaining central band q=ν,…,e−ν−1 has **strictly larger** w than every retained band: writing w=i(e+1−i) for i=q+1, its smallest central value is (ν+1)(e−ν), exceeding the outer maximum ν(e+1−ν) by e−2ν. So the individual coefficient ratio 3(e+1)/(3w−1) is strictly smaller on every central band. The otherwise unmatched band q=e has both coefficients zero. Consequently A₃/A₄ < R₃/R₄ by weighted averaging. The strict sign disappears at e=2ν, where the central band is empty.

It follows that A(p)/R(p) = A₄/R₄ − c/p + O(p⁻²), c>0, approaching its limit from below, and its derivative is eventually positive. Since primes are unbounded, some prime has value below that limit, and the minimum is attained among finitely many primes. No prime-gap estimate is needed.

## Exact finite search, including ties

For real p≥2, R(p)>0: each coefficient in the displayed bank below is nonnegative, with positive constant term. The numerator P=A′R−AR′ has degree six with positive leading coefficient A₄R₃−A₃R₄. Write P(2+x)=Σ a_j x^j. Set B=2+1+ceil(max_{j<6}|a_j/a₆|); via the Cauchy bound P has no real zero beyond B and A/R is strictly increasing there. Test all primes ≤B and the first prime above B by exact cross multiplication. For speed, isolate the real roots of P on [2,∞) instead: each monotone interval needs only its first prime on an increasing interval or last prime on a decreasing interval, with any critical prime included. Exact root isolation also makes genuinely tied prime values decidable; do not round a real optimizer to the nearest prime without comparing both sides.

Examples (ν,e)=(1,3),(2,5),(3,7) pick 7,11,17 respectively. The midpoint asymptote would pick none of these; the exact 2-switch alone would name no winner there. No universal single-minimum property for the real interpolation is claimed.

```js
function counts(e,v){
  e=BigInt(e); v=BigInt(v);
  const A=Array(5).fill(0n), R=A.slice();
  for(let q=0n;q<=e;q++){
    const n=e-q, w=(q+1n)*n, z=(q+1n)*(n+1n);
    const Z=[12n,6n*e,3n*q*n,0n,0n];
    const U=[-12n,-6n*e,10n-3n*q*(n-1n),3n*(e+1n),3n*w-1n];
    for(let j=0;j<5;j++){
      const t=z*Z[j]+w*U[j]; A[j]+=t; if(q<v)R[j]+=t;
    }
  }
  return [A,R];
}
function val(a,p){return a.reduceRight((t,c)=>t*p+c,0n)}
function choose(n,k){return k===0||k===n?1n:choose(n-1,k-1)+choose(n-1,k)}
function prime(n){if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true}
function winners(e,v){
  if(e===2*v)return [];
  const [A,R]=counts(e,v), P=Array(7).fill(0n);
  for(let i=0;i<=4;i++)for(let j=0;j<=4;j++)if(i!==j)
    P[i+j-1]+=BigInt(i-j)*A[i]*R[j];
  if(P[6]<=0n)throw Error("sign");
  const shift=P.map((_,i)=>P.slice(i).reduce((s,a,j)=>s+a*choose(i+j,i)*2n**BigInt(j),0n));
  let M=0n; for(const a of shift.slice(0,6)){
    const b=a<0n?-a:a, ceil=(b+shift[6]-1n)/shift[6]; if(ceil>M) M=ceil;
  }
  const B=3n+M; let best=[];
  for(let p=2n;;p++) if(prime(p)){
    const q=best[0]; const d=q===undefined?-1n:val(A,p)*val(R,q)-val(A,q)*val(R,p);
    if(d<0n)best=[p];else if(d===0n)best.push(p);
    if(p>B)return best;
  }
}
for(const [v,e,p] of [[1,3,7n],[2,5,11n],[3,7,17n],[3,8,7n],[1,7,2n]]){
  const out=winners(e,v); if(out.length!==1||out[0]!==p)throw Error("example");
}
```
