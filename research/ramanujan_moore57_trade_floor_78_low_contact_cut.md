# Low-contact routing raises the Moore-57 trade floor to 78 changed lines

This compares **two valid completions on the same labeled edge grid**, not existence of a first Moore graph. The [last 77-line census](https://github.com/eliottcassidy2000/math/blob/78abf9efbec6bd27b23c0a9d857f472065485bcb/research/moore57-77-line-trade-two-disjoint-neighbor-banks.md) leaves only 38×39, with minimum gain 25 and n≥1410 changed cells. The one cut below closes it.

Let s(x) be the gain degree, and d(x) the number of common neighbors of x in the 18×17 static rectangle (that is, neighbors of x that are retained in both completions). For **every** oriented gained edge xp one has
```
s(x)+d(p) ≥ 37.
```
Indeed p has 18 neighbors in static rows and 17 in static columns; their union has size 35−d(p). Each is a retained neighbor of p and has a unique old length-two route to x through a lost neighbor of x, because its new unique common neighbor with x is p. These old intermediates are distinct (else p and the repeated intermediate have two common neighbors in the old graph). The lost neighbors of x in p's row and p's column exist, are distinct, and cannot serve: a shared row or column forbids an off-diagonal one- or two-step route. Thus the union has size at most s(x)−2. This is the [earlier reciprocal-witness argument](https://github.com/eliottcassidy2000/math/blob/e6d12e2f2343e38c7002c0c5064ce362df6ef0de/research/gauss-moore57-trade-73-lines-minimum-gain-reciprocity.md) applied at every changed endpoint rather than just a minimum-degree one.

Let d=sum d(x) on changed cells, each d(x)≥5. At least b=max(0,n−floor((d−5n)/4)) sites have d(x)≤8. Each sends at least 25 gained incidences to sites with gain degree s≥29. Such recipients satisfy s²−625≥(216/29)s, because s−625/s is increasing. Thus the gain graph spends **at least 625n+ceil(5400b/29)** ordered changed pairs. This keeps a neighbor's local contact price tied to the other endpoint's gain degree. It is strictly stronger than requiring high-contact neighbors only around a minimum-gain center.

## Exact boundary replay

Use the [four-sector static-pair identity](https://github.com/eliottcassidy2000/math/blob/352df7e59ddc672a4a0d3bd66347b1368bb010b3/research/moore57-trades-seventy-six-lines-four-sector-static-pairs.md) and [two-pair budget](https://github.com/eliottcassidy2000/math/blob/76a9b5ceabeabc0124eff76b4afb0ecd27d516e8/research/moore57-grid-trades-seventy-seven-lines-two-pair-budgets.md). F is the least ordered-pair cost over integer lists with fixed size and sum. Let h count directed internal static-rectangle edges. Then w=22N+h is the total static-rectangle contact of all cells in the affected rectangle. The feasible interval [a,z] for d uses only minimum contact 5 and maximum 17, and the fact that exactly n of the A affected-rectangle cells change. The costs f and g are convex piecewise-linear integer costs, so adjacent-value bisection applies. The replay relaxes the problem by minimizing f and g independently and using the lowest contact-cut charge on [a,z] (at z). Even that relaxation has no survivor. No search over actual grid completions is used.

~~~js
const F=(s,n)=>{
 if(s<0||(!n&&s))return Infinity;
 if(!n)return 0;
 const k=Math.floor(s/n);
 return n*k*(k-1)+2*k*(s%n);
};
function min(f,a,b){
 while(a<b){const k=(a+b)>>1;if(f(k)<=f(k+1))b=k;else a=k+1;}
 return f(a);
}
const r=38,c=39,u=18,v=17,N=u*v,A=r*c,B=N*(u-1)*(v-1);
let survivors=0;
for(let n=1410;n<=A;n++){
 const cap=n*(n-1)-F(n,r)-F(n,c)-625*n;
 const f=d=>F(d,N)+F(n*u-d,u*c)+F(n*v-d,v*r);
 for(let h=0;h<=N*(v-1);h+=2){
  const w=22*N+h;
  const staticCost=F(h,N)+F(N*(u-1)-h,u*c)+F(N*(v-1)-h,v*r)+h;
  const a=Math.max(5*n,w-(A-n)*v),z=Math.min(w,n*v);
  if(a>z||staticCost>B)continue;
  const low=Math.max(0,n-Math.floor((z-5*n)/4));
  const delta=Math.floor((5400*low+28)/29);
  if(min(f,a,z)+delta>cap)continue;
  const g=d=>F(d,n)+F(w-d,A-n);
  if(staticCost+min(g,a,z)<=B)survivors++;
 }
}
if(survivors!==0)throw Error(survivors);
~~~
