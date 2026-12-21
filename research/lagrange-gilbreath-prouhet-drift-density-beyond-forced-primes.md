# Prouhet drift density beyond the forced primes

The [separated-seam density](https://github.com/eliottcassidy2000/math/blob/3f2555cdef070579b139e40ab5391f1a08d20e32/research/erdos-gilbreath-separated-seam-drift-exact-density.md) separates forced divisibility from a second loss among remaining residue classes. Apply this distinction to [Cauchy's common-phase six-cell Prouhet collar](https://github.com/eliottcassidy2000/math/blob/568c80c7a1b424faed2712ecf94b6061c2b8dced/research/cauchy-gilbreath-prouhet-collar-six-prime-classes.md) at dilation 3. Factoring out its exact forced prime product leaves an additional loss of order exp(-3.28423 m/log m) across the full CRT period. In contrast to the seam case, the coefficient is a mixture of three different piecewise-linear distribution functions.

## Exact local statistic and limiting distribution

For each unforced prime p>=5 through 12m+2, let N_p count the nonzero t=(9M)^(-1) mod p for which the maximum adjusted circular gap H_p(t) of Cauchy's decorated block supports is >m. The density among multiples of the exact forced product is the product of (N_p+1)/p; requiring all relevant unforced primes active changes each numerator to N_p. The +1 permits zero drift mod p. CRT supplies independence of residues, not primality.

For r=p mod 9 choose k with kr=-1 mod 9. Reduce each line i k/9 + a x mod 1, where (i,a) ranges across both decorated blocks. Let g_r(x) be their largest circular gap at x in [0,1]. With x=t/p these points approximate the discrete normalized starts within 8/(9p), as 9^(-1)=(1+kp)/9. The largest gap changes by at most twice that error under point perturbation, and the end collar changes the adjusted gap by at most 1/p. Consequently H_p(t)/p differs from g_r(t/p) by O(1/p) uniformly. Let R_r(y) be the measure of {x:g_r(x)>y}; it is piecewise affine, allowing jumps at flat segments. Reflection pairs r with -r, so only 1,2,4 are needed. The starting cutoffs of u=p/m are respectively h_r=3,9/2,9/5 by Cauchy's forced-prime theorem. At u>=12 the limiting survival is full (at most twelve points).

The exact two coefficients are
```
I = (1/3) sum_{r=1,2,4} integral_{h_r}^12 log R_r(1/u) du,
J = -(1/3) sum_{r=1,2,4} integral_{h_r}^12 log R_r(1/u) log u du.
log density = I m/log m + J m/log^2 m + O(m/log^3 m).
```
Numerical quadrature gives I approximately -3.28423 and J approximately +4.30985. The formulas, not the decimal evaluations, define the constants.

## Uniform error control

The circular order changes only at points on the 1/108 grid: coordinate differences have integral slope of absolute value at most four and intercept in ninths. On each grid subinterval, the max of its affine gaps has a finite piecewise-affine envelope. Thus acceptance among grid points t/p differs from R_r(1/u) by O(1/p) whenever 1/u stays more than a constant/p from the finite list of flat-envelope heights. Nonconstant pieces contribute at most O(1/p) by their nonzero slopes, and their interval endpoint rounding also costs O(1/p). This is the finite-envelope version of keeping the [marked path's exact transition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) rather than replacing it by a rank count.

Exclude bands of u-width (log m)^(-5) about the finite flat-height thresholds and h_r,12. The exact local factors at unforced primes are at least 1/p for either convention, so even counting all integers in these bands gives O(m/log^4 m + log m) in the logarithm. The integrals in the bands are negligible too: away from the initial cutoff the limiting probability is bounded below locally, and at that cutoff it is either bounded below or grows at least linearly in u-h_r. On the remaining set the relative error in replacing either exact local factor by R_r(1/u) is O(log^5 m/p). Its total is at most polylogarithmic since all relevant unforced p are of order m. The quantitative [fixed-modulus prime number theorem](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf) and partial summation now integrate each class against du/log(mu); the truncated integrand has variation O(log log m) by monotonicity. Expanding 1/log(mu) uniformly yields both terms. Requiring all unforced primes active preserves them. No claim follows about the first surviving drift or consecutive-prime attainment.

## Envelope replay

The code evaluates the exact integrals numerically by first finding every envelope segment. Between gap-value endpoints R_r is affine in its argument, including the case of a flat gap contributing a jump between intervals.

```js
const A=[0,2,2,4,3,4,2,2,0], B=[0,2,3,2,4,4,2,2,0];
const mod=(a,p)=>(a%p+p)%p;
function envelope(r){
 const k=[1,2,4,5,7,8].find(k=>(k*r+1)%9===0), R=[];
 for(let j=0;j<108;j++){
  const l=j/108,h=(j+1)/108,x=(l+h)/2;
  const L=A.flatMap((a,i)=>[a,...(a===B[i]?[]:[B[i]])].map(b=>{
   const z=mod(k*i,9)/9;return [z-Math.floor(z+b*x),b];
  })).sort(([a,b],[c,d])=>a-c+(b-d)*x);
  const G=L.map(([a,b],i)=>{const [c,d]=L[i+1]??[1+L[0][0],L[0][1]];return [c-a,d-b]});
  const T=[l,h];
  for(const [a,b] of G)for(const [c,d] of G)if(b!==d){const t=(c-a)/(b-d);if(t>l+1e-12&&t<h-1e-12)T.push(t)}
  T.sort((a,b)=>a-b);
  for(let i=1;i<T.length;i++)if(T[i]-T[i-1]>1e-12){
   const [s,t]=[T[i-1],T[i]],f=x=>Math.max(...G.map(([a,b])=>a+b*x));
   R.push([t-s,Math.round(f(s)*1e12)/1e12,Math.round(f(t)*1e12)/1e12]);
  }
 }
 return R;
}
function constants(r,N){
 const E=envelope(r),h=({1:3,2:4.5,4:1.8})[r];
 const T=[...new Set([h,12,...E.flatMap(([,a,b])=>[1/a,1/b].filter(t=>t>h+1e-10&&t<12-1e-10))])].sort((a,b)=>a-b);
 function rho(y){let ans=0;for(const [w,a,b] of E){const l=Math.min(a,b),u=Math.max(a,b);ans+=w*(y<l?1:y>=u?0:(u-y)/(u-l));}return ans;}
 let I=0,J=0;
 for(let i=1;i<T.length;i++){
  const a=T[i-1],b=T[i], x=(2*a+b)/3,y=(a+2*b)/3;const fx=rho(1/x),fy=rho(1/y);
  const s=(fy-fx)/(1/y-1/x),t=fx-s/x;
  for(let j=0;j<N;j++){const u=a+(b-a)*(j+.5)/N,v=Math.log(Math.max(Number.MIN_VALUE,s/u+t))*(b-a)/N;I+=v;J-=v*Math.log(u);}
 }
 return [r,I,J];
}
console.log([1,2,4].map(r=>constants(r,100000)));
```
