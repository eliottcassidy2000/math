# Exact minimum of the disjoint dyadic octahedral family

The [dyadic nonoverlap theorem](https://github.com/eliottcassidy2000/math/blob/28b1f59d6f66beecfdaf031835d97f225c173398/research/gauss-pollock-fcc-dyadic-density.md) and [uniform collision-plane result](https://github.com/eliottcassidy2000/math/blob/28b1f59d6f66beecfdaf031835d97f225c173398/research/gauss-pollock-distinct-octahedral-window-collision-planes.md) already imply positive lower density. The constant tail in the dyadic count is **1/28, not 1/56**: each fully included lower scale contributes 2b³. Correcting that term and minimizing gives an exact family liminf between **0.04706673 and 0.04706675**. In particular the density bound for seven distinct positive octahedral numbers improves from 4% to more than 4.7066%. This counts the exhibited family only, not all representations and not pointwise Pollock coverage.

## Corrected profile

Use J(v) and F(t) from the prior dyadic note, and choose the largest active dyadic scale a, so t=X/a³ lies in [6,48). The boundary scale a contributes a³F(t), the next scale a³F(8t)/8. All levels b≤a/4 are fully included; their sum is
```
2(a/4)^3 (1+1/8+1/8²+...) = a³/28
```
up to a bounded initial-scale discrepancy. The Riemann errors are O(a²), and the uniform bounded misses per singleton have smaller total O(a), as before. Thus the ratio for the family is G(t)/t+O(1/a), with G(t)=F(t)+F(8t)/8+1/28. In particular the left profile at 48 agrees with the right profile at 6, as required when the dyadic scale changes. Every phase t is approached by integer cutoff sequences, so the liminf is precisely the minimum of this profile.

## Exact location and numerical enclosure

Write C=(3/2)^(1/3). On [0,128/3], J'(v)=C v^(1/3), and above that point J'(v)=4; for v<0 it is zero. For 6<t<8, F''(t)=C(t−6)^(-2/3)/12. If 6<t<19/3, the possibly negative contribution of the second scale is at worst −8C(8t−8)^(-2/3)/12. Here t−6≤1/3 and 8t−8≥40, so the positive term strictly exceeds that bound. If t≥19/3 the second scale is constant. Therefore G is strictly convex on (6,8) (with the finitely many transition points interpreted by one-sided derivatives). The sign of the derivative of G(t)/t is the sign of Q(t)=tG'(t)−G(t), strictly increasing there. The integer certificate below checks opposite signs at 6.0012737 and 6.0012739.

On [8,48], G is concave: the equal-length increment J'(t−6)−J'(t−8) is nonincreasing, since J' is concave on nonnegative arguments. The tail term and the previous scale are constant. The quotient of a concave function by t>0 cannot dip below the smaller endpoint ratio, by the chord inequality. At 48 the ratio equals the value at 6. At 8 it exceeds (1/2+2/7)/8 since F(8)=(3/16)24^(1/3)>1/2. The bracketed interior minimum is therefore global and unique. Using monotonicity of G, the checks bound G(t*)/t* below by G(L)/U and above by G(U)/L.

The nonoverlap part still depends on the named singleton residue. This correction only repairs a saturated-scale tail; it does not replace the residue argument by area comparison.

## Integer certificate
```js
const S=10n**10n;
function D(x){
 if(x<=0n)return [0n,0n];
 let a=0n,b=4n*S;
 while(b-a>1n){let m=(a+b)/2n;if(2n*m*m*m<=3n*x*S*S)a=m;else b=m;}
 return [a,b];
}
function bounds(t){
 const x=[t-6n*S,8n*t-6n*S,8n*t-8n*S],I=x.map(D);
 // Dnum/Dden bounds G, with Dnum interval.
 const lo=168n*x[0]*I[0][0]+21n*x[1]*I[1][0]-21n*x[2]*I[2][1]+32n*S*S;
 const hi=168n*x[0]*I[0][1]+21n*x[1]*I[1][1]-21n*x[2]*I[2][0]+32n*S*S;
 const den=896n*S*S;
 // Derivative of G is a signed sum of the three D values divided by 4.
 const qlo=224n*t*(I[0][0]+I[1][0]-I[2][1])-hi;
 const qhi=224n*t*(I[0][1]+I[1][1]-I[2][0])-lo;
 return {lo,hi,den,qlo,qhi};
}
const L=60012737000n,U=60012739000n,a=bounds(L),b=bounds(U);
if(a.qhi>=0n||b.qlo<=0n)throw Error("root bracket");
if(a.lo*S*100000000n<=4706673n*a.den*U ||
   b.hi*S*100000000n>=4706675n*b.den*L)throw Error("density bracket");
```
