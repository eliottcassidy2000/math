# A fourth shared phase always loses mass at the extremal triple

Fix the extremal triple of offsets 0,3,6 from the [three-phase fence](https://github.com/eliottcassidy2000/each-problem/commit/26593d76862732941c61cca7b35f61c88e526e88). A fourth distinct real offset f always lowers its limiting normalized good fraction below 2/3. For integer f the exact maximum is **55/84**, attained exactly at f=1,2,4,5. If all successive gaps in the four offsets must be at least 3, the exact maximum is **5111/8820**, attained at f=21 and f=−15.

## Strict loss for any real offset

Use slow time t∈[0,1] and a phase circle of circumference 14 with forbidden arc length 2. When f is outside [0,6], for sufficiently small positive t the four centers can be placed on one real interval and the new extreme arc strictly extends its covered interval. When f is strictly between two adjacent members j,j+3 of {0,3,6}, at t=2/3 its radius-one arc contains the midpoint of the two base centers in its interior. For t just above 2/3 a positive uncovered gap opens at this midpoint. The new arc covers part of that gap. Either case gives positive integrated loss. No uniform strict gap over arbitrary real f is claimed.

## Uniform integer extremum

Reflection and translation replace f by 6−f, so it suffices to test positive integers other than 3,6. The gap≥3 constraint then means f≥9.

Let B(t) be the union of the three base arcs, of mean measure fraction 1/3, and C_f(t) the fourth arc of fraction p=1/7. If B is fixed while C_f makes a full turn, their mean intersection is p times the measure fraction of B. On each complete time block of length ℓ=14/f, freeze B at the block's left end. At time distance u, the two moving base centers translate by 3u and 6u, so the change in the union in symmetric-difference fraction is at most 18u/14. Integrating the physical intersection error and the independent proxy error gives at most (1+p)9/f over the full blocks. The incomplete block costs at most pℓ because both compared quantities lie in [0,p]. Thus the safe fraction is at most
4/7+86/(7f).
For every f≥1601 this is strictly below 5111/8820, which is itself below 55/84. Both extremal values thus follow by exact integer integration for 1≤f≤1600, excluding 3,6.

The code uses every breakpoint where a pair separation reaches 0 or ±2 modulo 14. Total bad length is the sum of min(2,gap) around the sorted circle. The exact grid denominator is the lcm of the six absolute separations of the offsets. Between breakpoints the covered fraction is linear, so the trapezoid sum is exact.

```js
const certify=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const calc=(f)=>{
const D=[0n,3n,6n,f], gaps=D.flatMap((x,i)=>D.slice(i+1).map(y=>y>x?y-x:x-y));
const L=gaps.reduce(lcm,1n),P=14n*L;
let pts=new Set([0n,L]);for(const g of gaps)for(let j=0n;14n*j-2n<=g;j++)for(const k of [-2n,0n,2n]){const x=(14n*j+k)*(L/g);if(x>0n&&x<L)pts.add(x)}
pts=[...pts].sort((a,b)=>a<b?-1:a>b?1:0);
const cap=x=>x<2n*L?x:2n*L;
const F=t=>{const a=D.map(v=>v*t%P).sort((x,y)=>x<y?-1:x>y?1:0);return a.reduce((s,x,i)=>s+cap(i?x-a[i-1]:P+a[0]-a[3]),0n)};
let area=0n;for(let i=1;i<pts.length;i++)area+=(pts[i]-pts[i-1])*(F(pts[i])+F(pts[i-1]));const z=28n*L*L;return [z-area,z]
};
let best=[0n,1n],eq=[],all=[0n,1n],aEq=[];
for(let f=1n;f<=1600n;f++){if(f===3n||f===6n)continue;const v=calc(f);if(f>=9n){const s=v[0]*best[1]-v[1]*best[0];if(s>0n){best=v;eq=[Number(f)]}else if(s===0n)eq.push(Number(f))}const t=v[0]*all[1]-v[1]*all[0];if(t>0n){all=v;aEq=[Number(f)]}else if(t===0n)aEq.push(Number(f))}
const irre=v=>{const g=gcd(...v);return v.map(x=>String(x/g))};
return {spaced:irre(best),eq,all:irre(all),aEq}
};
console.log(certify());
```

This classifies extensions of the **particular extremal triple**, not the global four-phase optimization over arbitrary first three offsets. It makes no general Lonely Runner claim.
