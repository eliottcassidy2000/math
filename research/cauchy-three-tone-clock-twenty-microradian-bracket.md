# A 0.00002-radian unrestricted bracket for the three-tone clock

For the named spectrum {0,δ,2δ}, the infimum phase horizon T* over all positive correlated clocks satisfies

    7.98882 < T* ≤ 7.98884.

The upper bound uses 25 states on a rational common time mesh. The lower bound allows continuous laws with arbitrarily many states. This sharpens the [first close primal–dual bracket](https://github.com/eliottcassidy2000/math/blob/51a4b5abc9bbb1f6323f95726056e8f180b25f70/research/heraclitus-artin-three-harmonic-continuum-primal-dual-bracket.md) and the [subsequent lower certificate](https://github.com/eliottcassidy2000/math/blob/29c23a3c1c170db87c6447f96fbd6a171c24609d/research/hardy-artin-three-line-continuous-horizon-tight-bracket.md). It is not an arithmetic divisor result.

## Five moments

Use three nonnegative phase allocations (x,y,z) with fixed sum T, including a slack port. The tests are exp(i(ax+by+cz)) for harmonic labels in {0,1,2} up to a common shift, with the all-equal case omitted. A common shift multiplies by a deterministic scalar; thus one can recover the original tests by subtracting the label on z, and permuting ports preserves the entire family. Averaging over permutations therefore preserves exactness. In the symmetric model the three labels are either all different or comprise two equal and one distinct. Subtracting the repeated label in the latter case gives marginal frequency ±1 or ±2; subtracting the middle label in the former gives a pair difference. The five real readings are the averages across the ports of cos(x), sin(x), cos(2x), sin(2x), and the average across the three pairs of cos(x−y). All 18 distinct nonconstant tests vanish exactly iff those five vanish.

## Lower certificate, including between-grid points

At T=7.98882 let F be minus the dot product of the five readings with d=(0.51124568, −1.46685160, −0.66924095, −0.62948415, 1). On the full barycentric mesh of side 7500, the integer replay below checks F>3·10⁻⁶ (only sorted triples need testing). Triangulate the simplex by the elementary mesh triangles of step h=T/7500. An arbitrary point is the barycenter of a probability law on its triangle's vertices. Each coordinate at those vertices has range at most h; each coordinate difference has range at most 2h. Taylor expansion about the mean cancels the linear term, and the variance of a variable of range R is at most R²/4. The resulting absolute interpolation error is bounded by

    h²[(|d₁|+|d₂|)/8 + (|d₃|+|d₄|)/2 + |d₅|/2] < 2h² < 3·10⁻⁶.

Thus F is strictly positive on the whole simplex, ruling out vanishing moments. A clock with smaller time can be tested against this simplex by placing all unused time in z. Strictness for the infimum also follows from weak compactness of measures on a bounded time simplex (or from the strict positive gap and uniform continuity under rescaling).

## Upper certificate

At T=7.98884 use the six permutation orbits given by pairs (x,y) below, with z=T−x−y. Three orbits have six points each, two have three each, and one is the center. Every exact coordinate is a multiple of 1/9,000,000 in phase units. The six-by-six linear system uses the normalization and five readings. Cramer's rule with exact trigonometric entries gives positive weights by sign-certified determinants. The approximate orbit probabilities, in order, are 0.24570838, 0.20587082, 0.14285565, 0.06166156, 0.15496327, 0.18894030.

## Integer replay (JavaScript)

Trig evaluation uses scale 10^40 and argument magnitude at most 16. The first omitted Taylor term bounds the alternating tail (less than 10⁻⁸⁰); rounding of each recurrence contributes at most one unit locally, and its later propagation has total factor at most cosh(16), because the denominator products dominate the corresponding factorials. Including input rounding, every scaled matrix entry divided by Q has error less than 10⁻²⁸. The same holds with room to spare for lower mesh readings; the integer replay in fact gives a minimum exceeding 3.4·10⁻⁶, enough to cover rounding. For six-by-six determinants of scaled entries divided by Q, the permutation expansion gives error at most 6!·6·4⁵·10⁻²⁸ < 10⁻²⁰, within the sign margins checked below.

```js
const Q=10n**40n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>16n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=160;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}
function rows(T,m){
 const x=Array.from({length:m+1},(_,i)=>T*BigInt(i)/BigInt(m));
 const C=x.map(v=>sc(v,false)), S=x.map(v=>sc(v,true));
 const D=x.map(v=>sc(2n*v,false)), E=x.map(v=>sc(2n*v,true));
 return (i,j)=>{
   const k=m-i-j;
   return [3n*Q,C[i]+C[j]+C[k],S[i]+S[j]+S[k],D[i]+D[j]+D[k],
     E[i]+E[j]+E[k],C[Math.abs(i-j)]+C[Math.abs(i-k)]+C[Math.abs(j-k)]];
 };
}
const L=rows(798882n*Q/100000n,7500);
const d=[51124568n,-146685160n,-66924095n,-62948415n,100000000n];
let lower=null, count=0;
for(let i=0;i<=2500;i++)for(let j=i;j<=(7500-i)/2;j++){
 const R=L(i,j);
 const z=-d.reduce((s,y,k)=>s+y*R[k+1],0n);
 if(lower===null||z<lower)lower=z;
 count++;
}
if(lower<=3n*Q*100000000n*3n/1000000n)throw Error("lower");
function det(A){
 if(A.length===1)return A[0][0];
 return A[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n);
}
function upper(T){
 const a=n=>Q*BigInt(n)/10000n;
 const pairs=[[0n,a(33645)],[a(12995),a(12995)],[T/3n,T/3n],
  [0n,T*154n/360n],[a(13025),a(13025)],[0n,a(33905)]];
 const P=pairs.map(([x,y])=>{
   const z=T-x-y,W=[x,y,z],v=(f,h)=>W.reduce((s,t)=>s+sc(h*t,f),0n);
   return [3n*Q,v(false,1n),v(true,1n),v(false,2n),v(true,2n),
       sc(x-y,false)+sc(x-z,false)+sc(y-z,false)];
 });
 const A=P[0].map((_,j)=>P.map(col=>col[j]));
 const B=[3n*Q,0n,0n,0n,0n,0n];
 const H=det(A);
 const num=P.map((_,j)=>det(A.map((row,i)=>row.map((x,k)=>k===j?B[i]:x))));
 if([H,...num].some(x=>abs(x)<=10n**220n)||num.some(x=>x*H<=0n))throw Error("upper");
 return num.map(x=>Number(x*1000000000n/H)/1e9);
}
const w=upper(798884n*Q/100000n);

console.log({count, lower:lower.toString(), w});
```

## Archive transfers

- [March: near-transitive tournament determinant](https://github.com/eliottcassidy2000/math/commit/dc318274e8a5c263daf5a09b47364407144b79fa). Eliminate redundant observables before taking determinants; here a 6×6 moment determinant rather than an 18-row complex test.
- [June: interval Fejér certificates](https://github.com/eliottcassidy2000/math/commit/c559ff6340e5511d55dcd6fad7ec8fdd47261500). Replace a finite sign sample by a uniform margin; here barycentric variance gives an error quadratic in the mesh size.
- [Later archive: centered cusp quadrature](https://github.com/eliottcassidy2000/math/commit/bebac65a80e228cf659b5903f5fe2f0fbcc66e59). Separate exact quadrature identities from approximate analytic evaluations; here determinant signs, not rounded weights, guarantee positivity. No genus-two input is used.
