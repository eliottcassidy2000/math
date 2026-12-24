# Exact global four-phase fence for all integer gaps at least three

In the shared-fast-phase model on [0,1/14], take offsets
0, d, d+e, d+e+f, with integer d,e,f≥3.
The maximum normalized safe fraction is **5251/8820**, uniquely at gaps **(3,15,3)**. Thus the optimal quadruple is {0,3,18,21}: it beats the best extension of the worst triple {0,3,6}, which has safe fraction 5111/8820. This answers the [fourth-phase follow-up](https://github.com/eliottcassidy2000/each-problem/commit/8a4b4ff89eb6977335ed551f85bbbfe797ed6967). The result is about the limiting shared-phase model, not the unrestricted Lonely Runner conjecture.

## Cut the infinite search to a finite bank

Use slow time t∈[0,1], circle length 14, and four bad arcs of length 2. Let J(g) be the average normalized intersection of two arcs whose relative speed is g. The [triangular-tent formula](https://github.com/eliottcassidy2000/math/commit/74606fab00f2ce548401f638646cee4239b2de83) gives
J(3)=1/21, J(4)=1/28, J(5)=1/35, J(7)=1/49,
J(g)≤3/112 for g≥6, and J(g)≤P(g)=1/49+36/(343g).
For the last inequality, if g=14q+r, the integral numerator is 4q+R(r) with R as in the linked proof, and max[R(r)−2r/7]=72/49 for real r∈[0,14]. Bonferroni bounds the safe fraction by 3/7 plus the sum of all six pair intersections.

* If at least two consecutive gaps are ≥32, at most one pair distance is below 32. The bound is 3/7+1/21+5P(32)<5251/8820.
* Suppose exactly one gap is ≥256 and it is the middle one. Unless d=f=3, the bound is 3/7+1/21+1/28+4P(256)<5251/8820.
* Suppose exactly one gap is ≥256 and it is an outer one. Three cross-cluster pair intersections are at most P(256). For the three remaining offsets, the sum of the three pair intersections is bounded by 1/21+1/28+1/49 if the two small gaps are 3,4; by 1/21+1/35+3/112 if they are 3 and ≥5; and by 2/28+3/112 if both are ≥4. Each inserted in the Bonferroni bound is below the target. The remaining case, small gaps 3,3, contains {0,3,6} after reflection and translation. The [sharp consecutive-triple extension bound](https://github.com/eliottcassidy2000/math/commit/d953f336c2e55ac8d118af234f6b56bf2a3849de) excludes it.

For the residual unbounded middle-gap family (3,e,3), let c=e+3 be the speed between the starts of the two pairs. On each full rigid-translation block of duration ℓ=14/c freeze the internal separation of each pair at the left endpoint. For frozen pairs the average safe fraction is the product of their safe fractions because one pair translates across the entire phase circle. For the actual and independent models together, the integrated normalized variation over full blocks is at most 12/c: a distance u into one block moves one center in each pair by 3u, costing at most 12u/14 per model. The terminal partial block costs at most 14/c. Thus the safe fraction is at most E[Q(t)²]+26/c, where Q(t)=5/7+(2−3t)_+/14 is the safe fraction of either pair. Direct integration gives E Q²=257/441, so e≥2101 is excluded.

## Exact residual replay

This leaves all three gaps ≤255 with at most one ≥32, and the family (3,e,3) for 256≤e≤2100. Reflection permits d≤f. The integer Bonferroni prefilter uses rounded-UP pair intersections (grid 10⁻⁹) and exact integer comparisons, so it cannot discard a maximizer. The survivors are integrated using exact trapezoids between pair-separation breakpoints 0 or ±2 modulo 14. There are 300,284 candidate gap triples after reflection and tail exclusion, of which 2,397 need exact clipping. The unique maximizer is (3,15,3).

```js
const certify=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const calc=(D)=>{
const gaps=D.flatMap((x,i)=>D.slice(i+1).map(y=>y>x?y-x:x-y));
const L=gaps.reduce(lcm,1n),P=14n*L;
let pts=new Set([0n,L]);for(const g of gaps)for(let j=0n;14n*j-2n<=g;j++)for(const k of [-2n,0n,2n]){const x=(14n*j+k)*(L/g);if(x>0n&&x<L)pts.add(x)}
pts=[...pts].sort((a,b)=>a<b?-1:a>b?1:0);
const cap=x=>x<2n*L?x:2n*L;
const F=t=>{const a=D.map(v=>v*t%P).sort((x,y)=>x<y?-1:x>y?1:0);return a.reduce((s,x,i)=>s+cap(i?x-a[i-1]:P+a[0]-a[3]),0n)};
let area=0n;for(let i=1;i<pts.length;i++)area+=(pts[i]-pts[i-1])*(F(pts[i])+F(pts[i-1]));const z=28n*L*L;return [z-area,z]
};

const pair=[0];for(let g=1;g<=768;g++){const r=g%14,R=r<=2?4*r-r*r:r<=12?4:4+(r-12)**2;pair[g]=Number((BigInt(8*Math.floor(g/14)+R)*1000000000n+BigInt(28*g-1))/BigInt(28*g));}
let bestN=0n,bestD=1n,eq=[],clips=0,bank=0;
const test=(d,e,f,prune)=>{
bank++;
if(prune){
 const upper=Math.ceil(3e9/7)+pair[d]+pair[e]+pair[f]+pair[d+e]+pair[e+f]+pair[d+e+f];
 if(8820*upper<5251000000000)return;
}
clips++;
const v=calc([0n,BigInt(d),BigInt(d+e),BigInt(d+e+f)]), diff=v[0]*bestD-v[1]*bestN;
if(diff>0n){[bestN,bestD]=v;eq=[[d,e,f]]}else if(diff===0n)eq.push([d,e,f]);
};
for(let d=3;d<=255;d++)for(let e=3;e<=255;e++)for(let f=d;f<=255;f++)
if(+(d>=32)+ +(e>=32)+ +(f>=32)<=1)test(d,e,f,true);
for(let e=256;e<=2100;e++)test(3,e,3,false);
const g=gcd(bestN,bestD);return {best:[String(bestN/g),String(bestD/g)],eq,clips,bank}
};
console.log(certify());
```
