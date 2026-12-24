# Unequal gaps cannot beat the arithmetic three-phase fence

For integer gaps d,e≥3, let P(d,e) be the common-fast-phase safe fraction on t∈[0,1/14] for offsets 0,d,d+e. Then
- max P(d,e)=2/3, uniquely at (3,3);
- among unequal gaps the exact maximum is 119/180, uniquely at (3,15) and (15,3).

This concerns the shared-phase limit and gives a uniform gap of 1/180 below 2/3 when the offsets are unequal. By the [common rational block lemma](https://github.com/eliottcassidy2000/each-problem/commit/186241ae25ad82b743e60a03d43430e430e71ce1), the normalized physical good mass for speeds a,a+d,a+d+e is at most 119/180+[8(2d+e)+14]/a when d≠e. For fixed gaps the limit is attained. This is not an unrestricted Lonely Runner bound.

## Exact proof with a finite residual check

Rescale slow time to t∈[0,1] and the phase circle to circumference 14. Each forbidden arc has length 2. Reflection and translation of the phase centers exchange d,e, so assume d≤e. Equal gaps were handled in the source.

For two arcs whose center speeds differ by g, their mean intersection fraction is J(g)/(14g), where
J(g)=4 floor(g/14)+R(g mod 14),
and R(r)=2r−r²/2 for 0≤r≤2, R(r)=2 for 2≤r≤12, R(r)=2+(r−12)²/2 for 12≤r≤14. This is the integral of the triangular overlap on one period. For integer g≥6 the ratio is at most 3/112 (attained at 16): for g≥14 use R(r)−3r/8≤5/4 at each integer residue and g=14q+r with q≥1. For 6≤g≤13 direct substitution suffices. The g=4 ratio is 1/28. Therefore when d≥4,e≥6, inclusion-exclusion without the triple term gives safe fraction at most 4/7+1/28+2(3/112)=37/56<119/180. The only remaining unequal case with d≥4,e<6 is (4,5), for which the pair bound using g=4,5,9 is already strictly below 119/180.

Now take d=3 and c=e+3. The union B(t) of the first two arcs has mean fraction 5/21. Let C(t) be the third arc and p=1/7. If B were held fixed while C made a whole turn, their average intersection would be p times the size fraction of B. In each full block of length ℓ=14/c, freeze B at the left endpoint. At distance u into the block its moving arc translates by 3u, so the symmetric difference, measured as a fraction of the phase circle, is at most 6u/14. The mean absolute error in the physical intersection plus the independent proxy is thus at most (1+p)·3ℓ/14 over the full blocks. The incomplete block contributes at most pℓ, since both compared quantities lie in [0,p]. Therefore the mean intersection differs from 5/147 by at most (38/7)/c. This gives
P(3,e)≤32/49+38/[7(e+3)].
At e≥672 the right side is strictly below 119/180.

For e=4,…,671, the following exact integer integration gives unique maximum at 15. The union length of three equal arcs is the sum over circular gaps of min(gap,2). Every change in linear formula occurs at a separation 0 or ±2 modulo 14, so the breakpoints include precisely the required places; extra breakpoints are harmless. The grid denominator is lcm(3,e,e+3), and the trapezoidal integral is exact at every grid subinterval.

```js
const certify=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const calc=(d,e)=>{
const C=d+e,L=lcm(lcm(d,e),C),P=14n*L;
let pts=new Set([0n,L]);for(const g of [d,e,C])for(let j=0n;14n*j-2n<=g;j++)for(const k of [-2n,0n,2n]){let x=(14n*j+k)*(L/g);if(x>0n&&x<L)pts.add(x)}
pts=[...pts].sort((a,b)=>a<b?-1:a>b?1:0);
const cap=x=>x<2n*L?x:2n*L;
const F=t=>{let x=d*t%P,y=C*t%P;if(x>y)[x,y]=[y,x];return cap(x)+cap(y-x)+cap(P-y)};
let area=0n;for(let i=1;i<pts.length;i++)area+=(pts[i]-pts[i-1])*(F(pts[i])+F(pts[i-1]));const z=28n*L*L;
return [z-area,z]
};
let best=[0n,1n], equal=[];
for(let e=4n;e<=671n;e++){const v=calc(3n,e),s=v[0]*best[1]-v[1]*best[0];if(s>0n){best=v;equal=[Number(e)]}else if(s===0n)equal.push(Number(e))}
const g=gcd(...best);
return {best:best.map(x=>String(x/g)),equal,exception45:calc(4n,5n).map(String)}
};
console.log(certify());
```
