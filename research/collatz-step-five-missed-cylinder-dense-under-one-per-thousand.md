# The step-five missed cylinder has dense but very small all-length rival coverage

Use the shortcut Collatz map and the step-five branch `11011` of the depth-64 nondescending, no-111 corridor. Put x=507+512u, restrict u=1 mod 3^14 and x≥27584393904123, and set Y=(81x+85)/32. A *fresh* smaller source takes a different final incoming edge to Y than the edge of the marked seed. The first reverse step is therefore E. [The shortest receipt is 49](https://github.com/eliottcassidy2000/math/blob/3634d6df9aa4a049cc6fe87c96930aada40dcca6/research/collatz-step-five-missed-ternary-cylinder-sharp-49-ordinary-rival.md); [Hadamard's previous all-length bound](https://github.com/eliottcassidy2000/math/blob/e0eea0f46edf78283cf68784eec47e6fcc9ded69/research/collatz-step-five-all-length-ordinary-rival-phase-bound.md) gave a cover below 0.346%.

**All** fresh smaller-source receipts, of arbitrary finite length, are contained in one open relative 3-adic cover of normalized Haar measure **less than 1/1000**. The bound is below 0.000910 by exact outward rounding. Nevertheless the cover is **dense**: every finite ternary refinement contains a narrower cylinder with a genuine smaller fresh source on all sufficiently large lifts. After imposing any one of the original depth-64 dyadic seed classes and the square chord, each such refined cylinder still has infinitely many actual positive integer witnesses. There is no claim about the integer natural density of the unbounded hitting set.

## A carry-aware tree budget

At a reverse prefix write z=y+at, x=X+St on a cylinder of normalized measure p. Here t≥0 is the integer lift parameter and is restricted further by x≥27584393904123. Let k=v3(a). Let Q be the supremum of (x+1)/(z+1) on eligible lifts. Before a first hit all z≥x; stop as soon as the prefix permits a smaller eligible lift, even if not every lift hits. Before stop, z is positive. Q is the maximum of the ratio at the least eligible lift and the limit S/a, since it is fractional linear. Set the budget to p·3^k·Q^(3/2). A stopping node has budget at least its cylinder measure.

The even inverse E(z)=2z satisfies E(z)+1≥(199/100)(z+1) before any hit, and the odd inverse O(z)=(2z−1)/3 satisfies O(z)+1=(2/3)(z+1) exactly. E leaves p and k unchanged. If k>0, O is either impossible or keeps p and lowers k by one. If k=0, O restricts to one ternary child: it divides p by 3 and leaves k=0. Restricting lifts cannot increase the sup compared with the same real inequality before that restriction. The sum of child budgets is therefore at most the parent budget times
`(100/199)^(3/2) + (3/2)^(3/2)/3 < 1`
(for instance the two terms are below 36/100 and 62/100, respectively, by squaring). This includes the integer carry and does not estimate a terminal event by negative log drift alone. Every cylinder witnessing a receipt sits inside a stopped cylinder. Summing over all finite horizons and using continuity from below bounds the entire union by any earlier surviving frontier plus the previously stopped cylinders.

The exact replay has **214,739 nodes at depth 44**, none stopped earlier or there. It bounds the sum of their budgets by 72073567978023098910269422 divided by 2^96. To avoid floating point, round the ratio upwards to a multiple of 2^−96, take an upward-rounded square root, multiply, and then round the full weighted contribution upwards in the same units.

## Why the thin cover is dense

Prescribe any further ternary digits of u first. The landing still has unit intercept mod 3. Whenever z is a unit, one parity of s makes E^s O legal. Among three successive choices of that parity, the pre-O residues modulo 9 rotate by multiplication by 4, and exactly one makes the new state divisible by 3. Choose a different one; in the first run take s positive for freshness. Repeat until the inverse state's coefficient is a 3-adic unit, consuming one deterministically available digit per O. Thereafter an arbitrarily long all-O suffix is legal on a nonempty subcylinder: for suffix length L, impose z+1=0 mod 3^L. That suffix multiplies the real shifted slope by (2/3)^L, so taking L large makes the total slope strictly less than the seed slope. All sufficiently large integer lifts in this subcylinder therefore give a smaller source. The square chord is q²=1793+1808u; on the original u=1 mod 3 class it is a unit square with unit derivative in q. Hensel plus CRT with the fixed dyadic corridor retains infinitely many positive roots. This shows dense availability on finer refinements, not full coverage and not a common phase covering all marked landings.

```js
const min=27584393904123n, m0=3n**14n, U=1n<<96n;
const cd=(a,b)=>(a+b-1n)/b;
function sr(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x*x===n?x:x+1n;x=y;}}
let totals=[];
function go(y,a,r,m,k,D,j){
 const X=507n+512n*r,S=512n*m,h=X>=min?0n:cd(min-X,S);
 const xn=X+S*h+1n,yn=y+a*h+1n;
 let [b,c]=xn*a>=S*yn?[xn,yn]:[S,a];
 if(j&&b>c)throw Error("possible hit before cutoff");
 while(totals.length<=j)totals.push([0,0n]);
 totals[j][0]++;
 let q=cd(U*b,c), root=sr(q*U);
 totals[j][1]+=cd(q*root*m0*3n**BigInt(k),U*m);
 if(j===D)return;
 go(2n*y,2n*a,r,m,k,D,j+1);
 if(!j)return;
 if(k){
   if(y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,r,m,k-1,D,j+1);
 }else{
   let i=0n;while((y+a*i)%3n!==2n)i++;
   go((2n*(y+a*i)-1n)/3n,2n*a,r+m*i,3n*m,0,D,j+1);
 }
}
go(2582n,1296n*m0,1n,m0,18,44,0);
if(totals[44][0]!==214739||totals[44][1]!==72073567978023098910269422n||1000n*totals[44][1]>=U)throw Error("budget");
```
