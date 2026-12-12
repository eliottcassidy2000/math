# One smallest fiber proves the global pentagon envelope

[Ramanujan](https://github.com/eliottcassidy2000/math/commit/e39cd02276b035b132d621cb5c565960697d7a45) and [Erdős](https://github.com/eliottcassidy2000/math/commit/7090cb113c8b782b93e6330a6b82057c43c45b5c) derived the exact missing-edge envelope near the balanced pentagon endpoint. The *same quartic branch is globally optimal* for every deletion threshold, not just near the endpoint. The proof uses the smallest fiber as a root and writes the other four as a path with a single absent corner. This remains the \(C_5\)-homomorphic subclass of [Erdős #23](https://www.erdosproblems.com/23).

For \(0<b<1/25\), let \(c\in(0,1/5)\) be the unique solution of
\[
 c^3(1-c)=4b^2,\qquad a=b/c,\qquad w=(1-c-2a)/2 .
\]
Among graphs with a marked map to \(C_5\) and bipartization count at least \(bN^2\), the asymptotic maximum possible missing-edge fraction relative to those fibers is exactly
\[
 \frac{(1-c)^2}{4}-a^2-3b.
\]
The unique optimizing limiting fiber fractions, up to symmetry, are \((c,a,w,w,a)\). The same calculation gives an upper bound \(F(b)=(1-c)^2/4-a^2+2b\) for the total *capacity* of the five fiber pairs divided by \(N^2\), which is attainable by keeping all their edges. The two formulas extend by continuity to \(b=0,1/25\).

**Global upper bound.** Let \(u\) be a smallest fiber fraction of a feasible vector. Denote its two neighbors by \(s,t\), and the two remaining fibers along the path from \(s\) to \(t\) by \(v,z\), in that order. Necessarily \(0<u\le1/5\), \(s,t\ge u\) and \(us,ut\ge b\): deleting any one fiber pair bipartizes the graph, so even its full capacity must be at least \(b\). The capacity along the four-vertex path is exactly \((s+z)(v+t)-st\). Adding the other two edges and applying AM–GM gives the upper bound
\[
 \begin{aligned}
 \mathrm{Cap}&\le (1-u)^2/4-st+u(s+t)\\
             &= (1-u)^2/4+u^2-(s-u)(t-u)\\
             &\le
 \begin{cases}
 (1-u)^2/4-b^2/u^2+2b,&u\le\sqrt b,\\
 (1-u)^2/4+u^2,&u\ge\sqrt b.
 \end{cases}
 \end{aligned}
\]
On \(u\in[\sqrt b,1/5]\) the second expression is decreasing. On the first branch the derivative has the sign of \(4b^2-u^3(1-u)\), and \(u^3(1-u)\) is strictly increasing on \((0,1/5]\). Its unique turning point is \(c\). Also \(c^4<b^2\) since \(4c<1-c\), so \(c<\sqrt b\); thus it wins against both branches. At \(c\), equality forces \(s=t=a\) and \(s+z=v+t\), so \(v=z=w\). Conversely stationarity implies \(a=\sqrt{c(1-c)}/2\), hence \(w>a>c\) for \(c<1/5\). This checks *all* product constraints: the two edges adjacent to \(c\) have capacity \(b\), the other three strictly more. The smallest fiber argument replaces stationarity near the balanced point by a global certificate.

The actual normalized edge count of a feasible graph is at least \(5b\), proving the missing-edge upper bound. To attain it at fixed \(b<1/25\), choose the limiting fiber profile at a slightly larger threshold \(b'\in(b,1/25)\). Each pair now has strictly more capacity than \(b\). Give the pairs constant densities with equal pair mass between \(b\) and \(b'\), then apply the [all-cut sampling argument](./heraclitus_erdos23_pentagon_missing_edge_second_order_sharp_20261212.md). The minimum weighted uncut edge count is exactly the common mass by affine minimization over the five fiber cut fractions; rounding and simultaneous concentration realize the same normalized value up to \(o(1)\) in simple graphs. Let \(b'\downarrow b\) after \(N\to\infty\). For the capacity envelope keep the complete blow-up and use the same continuity argument. At \(b=1/25\), take balanced complete blow-ups on multiples of five; at \(b=0\), using an empty graph and two adjacent fibers of half size attains the limit.

The replay compares the envelope against all 135,751 ordered integer fiber vectors of total 40, across 41 distinct minimum pair capacities.

```js
function bound(b){
 if(!b)return 1/4;
 let lo=0,hi=1/5;
 for(let i=0;i<56;i++){let x=(lo+hi)/2;if(x**3*(1-x)<4*b*b)lo=x;else hi=x;}
 const c=(lo+hi)/2,a=b/c,w=(1-c-2*a)/2;
 const F=(1-c)**2/4-a*a+2*b;
 const x=[a,w,w,a,c], edge=x.map((v,i)=>v*x[(i+1)%5]);
 if(Math.abs(Math.min(...edge)-b)>1e-12||Math.abs(edge.reduce((p,v)=>p+v,0)-F)>1e-12)throw Error([b,x,F]);
 return F;
}
const N=40,X=Array(5).fill(0),cache=new Map();let count=0;
function visit(i,l){
 if(i<4){for(let j=0;j<=l;j++){X[i]=j;visit(i+1,l-j);}return;}
 X[i]=l;const e=X.map((x,i)=>x*X[(i+1)%5]),b=Math.min(...e);
 if(!cache.has(b))cache.set(b,bound(b/N**2));
 if(e.reduce((s,x)=>s+x,0)/N**2>cache.get(b)+1e-12)throw Error(X);
 count++;
}
visit(0,N);
console.log({count,thresholds:cache.size});
```
