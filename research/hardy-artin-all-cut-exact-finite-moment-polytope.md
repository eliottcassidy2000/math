# The continuous all-cut clock is a finite moment polytope in every dimension

For n ports and horizon T, the whole permutation-averaged moment body is **exactly** the convex hull of at most n(1+floor(T/(2π))) explicit points. This reduces the unrestricted continuous problem to a finite feasibility test, not just a lower-dimensional continuous search. In particular the five-through-ten-port thresholds lie in the following certified intervals (open left, closed right):

| Ports | Lower | Upper | Orbit candidates at lower endpoint |
| ---: | ---: | ---: | ---: |
| 5 | 12.282938 | 12.282940 | 9 |
| 6 | 15.004036 | 15.004038 | 15 |
| 7 | 17.462150 | 17.462152 | 18 |
| 8 | 19.538693 | 19.538695 | 26 |
| 9 | 20.416016 | 20.416018 | 30 |
| 10 | 23.019079 | 23.019082 | 34 |

This sharpens the [all-dimensions collision skeleton](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1daacdae0a057d5676e801de969328717c2ff0c/sources/artin-all-cut-skeleton-all-dimensions.md) and explains the wrapped orbit of the [exact four-port solution](https://github.com/eliottcassidy2000/math/blob/00bca58ffeca18970c9963b83415e24ffe8aba8d/research/hardy-artin-tetrahedral-all-cut-exact-threshold.md). It applies to the all-cut bank, not to a general higher-harmonic bank or to arithmetic divisor locations.

## Proof: vary just two physical allocations

Let xⱼ≥0 with sum T, and let zⱼ=e^(ixⱼ). A permutation-averaged size-j cut is eⱼ(z)/binom(n,j). These complex coordinates come in complementary pairs: after rotation by e^(−iT/2), complementary moments are conjugates. There are n−1 real coordinates: a complex one for each size below n/2, and one real one for the middle size when n is even. Symmetrization preserves exactness, so the original named-cut problem is equivalent to the origin lying in the averaged moment body.

Take any real linear functional of these moments. Among its minimizers on the compact time simplex choose one maximizing Σ xⱼ². Consider two strictly positive allocations xᵢ=s+t and xⱼ=s−t. Hold s and all other ports fixed. Then

    zᵢ+zⱼ = 2 e^(is) cos t,   zᵢ zⱼ = e^(2is).

Each eⱼ is affine in zᵢ+zⱼ when the product and other roots are fixed, by expanding the two factors of the elementary-symmetric generating polynomial. The chosen real functional is therefore affine in cos t. If the two phases differ modulo 2π, sin t is nonzero. The interior stationarity condition then forces the coefficient of cos t to vanish. But now moving t slightly farther from zero leaves the minimum unchanged while strictly increasing Σ xⱼ². This contradicts the secondary maximization.

So **all positive allocations of the chosen minimizing state have the same phase modulo 2π**. If there are k positive ports and l whole turns across them, their common residue is b=(T−2πl)/k in [0,2π). The distribution of those turns between the k ports is invisible to the moments. Thus the point for this pair (k,l) is read from the polynomial

    (1+y)^(n−k) (1+e^(ib)y)^k ,

with the coefficient of y^j divided by binom(n,j) and rotated by e^(−iT/2). Conversely any listed point is physically attained by assigning b to each of k chosen ports and placing the l whole turns on one of them. If b=0, duplicated zero phases are harmless; implement using nonnegative rather than strictly positive allocations. Every real linear functional attains its minimum at one of the listed points. Finite-dimensional separation of compact convex sets proves equality of the entire moment bodies. The argument also gives a small exact test for arbitrary target feasible moment vectors and arbitrary linear objectives, not just all-zero feasibility.

## Exact endpoint brackets and an algebraic consequence

The replay checks a separating functional on every candidate at each lower endpoint (solve the indicated square system fixing its value to 1). At each upper endpoint it checks a positive solution for the listed support using Cramer's rule. Smaller horizons are excluded by deterministic padding: a fixed added allocation changes each named cut by a deterministic phase and preserves zero. The strict lower margin and continuity (or compactness of the state-law family) make the lower endpoint strictly below the minimum.

For any fixed n, there is also a finite exact algebraic decision procedure for the complete unrestricted threshold. The crude horizon (n−1)π suffices: use uniform bits of parity n−1 on n ports, spend π per one, then put the unused even number of π ticks on one port. Every proper sign character averages to zero. On the bounded search interval the allowed (k,l) list changes only at integer multiples of 2π. Fix an interval between such breaks and let L=lcm(1,…,n). Every matrix entry is a Laurent polynomial in z=e^(iT/(2L)) with algebraic coefficients (whole-turn shifts contribute roots of unity). The signs of all nonidentically-zero feasibility minors, including those with the origin adjoined, change only at finitely many algebraic points on the unit circle. Between consecutive roots feasibility is constant by the determinant sign tests for convex hull inclusion. Test root points themselves with exact comparisons. Thus the threshold is an explicitly isolatable algebraic **phase**, although the phase angle in radians need not be an algebraic number. This procedure need not be efficient at large n; the finite LP at a fixed T is considerably smaller.

## Integer replay

Entries have absolute value ≤1. The fixed-point scale is 10^70; Machin's formula for π and trig Taylor out to degree 220 give per-entry error <10^−54 for the absolute arguments <32 here (the absolute recurrence-roundoff amplification is bounded by a constant times exp(32), via factorial denominators). The finite candidate bounds l and b do not land near a break in any of these examples. Normalized determinants and the multilinear lower evaluations have size perturbed by <10^−44 by expansion into at most 10! terms of at most ten factors, including the indicated column substitutions. All checked sign margins are ≥10^−35. BigInt fraction-free elimination gives exact integer determinants; displayed float weights are informational.

```js
const Q=10n**70n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>32n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=220;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}


function at(k){let w=BigInt(k),pw=w,s=0n;for(let i=0;i<120;i++){s+=(i%2?-1n:1n)*(Q/(BigInt(2*i+1)*pw));pw*=w*w;}return s;}
const pi=16n*at(5)-4n*at(239);
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
function table(T,n){
 const m=new Map();
 for(let l=0;BigInt(l)*2n*pi<=T;l++)for(let k=1;k<=n;k++){
  const b=(T-BigInt(l)*2n*pi)/BigInt(k);
  if(b>2n*pi)continue;
  const w=[Q];
  for(let j=1;j<=n/2;j++){
   let x=0n,y=0n;
   for(let h=0;h<=j;h++){const f=C(k,h)*C(n-k,j-h),a=BigInt(h)*b-T/2n;if(f){x+=f*sc(a,false);y+=f*sc(a,true);}}
   w.push(x/C(n,j));if(j*2<n)w.push(y/C(n,j));
  }
  m.set(10*k+l,w);
 }
 return m;
}
function det(mat){
 const a=mat.map(r=>r.slice()),n=a.length;let prev=1n,sign=1n;
 for(let i=0;i<n-1;i++){
  let j=i;while(j<n&&a[j][i]===0n)j++;
  if(j===n)return 0n;
  if(i!==j){[a[i],a[j]]=[a[j],a[i]];sign=-sign;}
  const p=a[i][i];
  for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)a[j][k]=(p*a[j][k]-a[j][i]*a[i][k])/prev;
  prev=p;
 }
 return sign*a[n-1][n-1];
}
const replace=(M,j,b)=>M.map((row,i)=>row.map((a,k)=>j===k?b[i]:a));
const info=[
 [5,12282938,12282940,[51,20,40,30],[50,20,40,30,51]],
 [6,15004036,15004038,[62,50,40,61,30],[50,62,60,40,61,30]],
 [7,17462150,17462152,[71,50,60,40,72,30],[71,50,70,40,72,30,60]],
 [8,19538693,19538695,[70,40,60,83,82,81,50],[70,60,40,80,83,82,81,50]],
 [9,20416016,20416018,[50,40,90,92,91,70,93,60],[50,60,40,90,92,91,70,93,80]],
 [10,23019079,23019082,[80,40,102,70,60,101,100,50,103],[90,40,102,70,60,101,100,50,80,103]]
];
for(const [n,lo,hi,S,B] of info){
 const L=table(BigInt(lo)*Q/1000000n,n),U=table(BigInt(hi)*Q/1000000n,n);
 const M=S.map(i=>L.get(i).slice(1)),D=det(M),rhs=M.map(()=>Q),d=rhs.map((_,j)=>det(replace(M,j,rhs)));
 const sign=D<0n?-1n:1n,scale=Q**BigInt(n-1);
 if(abs(D)<scale/10n**35n)throw Error("dual norm");
 for(const p of L.values()){
  const z=d.reduce((s,a,i)=>s+a*p[i+1],0n)*sign;
  if(z<scale*Q/10n**35n)throw Error("dual "+n);
 }
 const A=Array.from({length:n},(_,j)=>B.map(i=>U.get(i)[j]));
 const E=det(A),b=A.map((_,j)=>j===0?Q:0n);
 const e=b.map((_,j)=>det(replace(A,j,b)));
 if(abs(E)<Q**BigInt(n)/10n**35n||e.some(x=>x*E<=0n||abs(x)<Q**BigInt(n)/10n**35n))throw Error("upper "+n);
 console.log({n,lo:lo/1e6,hi:hi/1e6,vertices:L.size,minweight:Math.min(...e.map(x=>Number(x*10n**12n/E)/1e12))});
}
```
