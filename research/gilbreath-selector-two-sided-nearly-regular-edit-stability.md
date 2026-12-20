# One rooted-cut method gives stability at both selector extremes

[Euler's lower-end stability](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8b/research/euler-selector-triangle-gap-balanced-cut-stability.md) turns low triangle count into an explicit balanced bipartition. Complementation gives the matching upper-end construction, and a degree-deviation term makes both valid for irregular and weighted cores.

## Exact finite upper-end counterpart

Let H be the complementary core, n even, and every degree be n/2−1. Let P count open wedges, counting each by its root and its unordered nonadjacent pair of neighbors. Choose a vertex v in at most P/n such wedges, and take the **closed** neighborhood of v as one shore. It has n/2 vertices. Its internal holes are precisely the open wedges at v. If there are h holes, regularity makes the other shore have h holes and forces exactly 2h crossing edges. Add both sets of internal missing edges, delete the crossing edges: precisely 4h≤4P/n edits give two balanced cliques. This is exactly the complementary graph of Euler's balanced bipartite construction. Such a complete complement does not assert the original arithmetic conjecture.

## Degree deviations allow a common weighted proof

Let W:[0,1]^2→[0,1] be symmetric and measurable, with degree d(x)=∫W(x,y)dy. Set
\[
\epsilon=\int(d-1/2),\quad \delta=\int|d-1/2|,\quad V=\int(d-1/2)^2,
\qquad t=t_3(W),\quad \bar t=t_3(1-W).
\]
Use L¹ distance over ordered pairs, equivalently the unordered-pair edit fraction in the large finite model. The distance to a balanced bipartite kernel is at most
\[
4t-3\epsilon-6V+2\delta \ \le\ 4t+5\delta.
\]
The distance to a union of two balanced cliques is at most
\[
4\bar t+3\epsilon-6V+2\delta\ \le\ 4\bar t+5\delta.
\]
In exactly half-regular cores the controlling statistics are t and \(\bar t=1/4-t\), precisely the two gaps in the [survival theorem](https://github.com/eliottcassidy2000/math/blob/e5ec0b1e9942cdc401c9b72c4d8869e8a1a3e9db/research/gilbreath-regular-critical-cores-sharp-survival-triangle-gap.md). The coefficient 4 cannot be reduced for weighted kernels: W=1/2 is L¹-distance 1/2 from any binary target and both triangle densities are 1/8.

### Proof and constructive version

For a root x set a(y)=W(x,y), a fractional choice of the first shore. Let m=∫a=d(x). Assign independent shore labels conceptually at the two coordinates y,z, with those respective probabilities. The indicator of a bipartite target edge then has expected value B(x;y,z)=a(y)+a(z)−2a(y)a(z). The expected edit cost is ∫[W+B−2WB], namely
\[
C_x=\int d +2m(1-m)-4\int a(y)d(y)\,dy+4t_x,
\]
where \(t_x=\iint a(y)a(z)W(y,z)\,dy\,dz\) is the root triangle density. Averaging in x gives \( \int C_x=3\int d-6\int d^2+4t=4t-3\epsilon-6V\).

Adjust a monotonically to a' with integral exactly one half, by adding mass if m<1/2 and removing if m>1/2; its L¹ change is exactly |m−1/2|. The edit cost changes by at most 2|m−1/2|: the function (u,v)↦u+v−2uv is 1-Lipschitz separately in u,v and |1−2W|≤1. The average adjusted cost is therefore bounded as stated, so some root attains the bound (or one can use any root within an arbitrarily small tolerance). Apply the same calculation to 1−W for the clique-union side. Expanding \(\bar t\) also gives the exact identity \(\bar t=1/4+3V-t\), explaining the correction to the half-regular deficit.

To round a' to a genuine balanced subset, approximate W in L¹ by step kernels on finite partitions, and in each part take a subset of measure equal to the integral of a' there (atomlessness). The fractional cost and the rounded cost agree for the approximant, since every term depends only on the masses per part. Both costs change by at most the L¹ approximation error for the true kernel. This proves the bound for the infimum over genuine balanced cuts, with arbitrarily accurate constructive rounding. For a simple graph on even n, a root's fractional membership is already binary, and moving exactly ||N(x)|−n/2| vertices balances it. No approximation or optimization is needed: inspect the n rooted cuts (or the closed neighborhoods for the complementary construction).

## Finite audit

The replay checks the rooted average identity and arbitrary deterministic balancing on both sides for all 32,768 simple graphs on six vertices. The graphon clique target has unit diagonal cells, so its finite ordered edit ledger includes exactly n diagonal entries; these are a constant, not vertex self-loops.

```js
const audit = ()=>{
const n=6, E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
let count=0;
for(let mask=0;mask<1<<E.length;mask++){
 const A=Array(n).fill(0),D=Array(n).fill(0);
 for(let k=0;k<E.length;k++)if(mask>>k&1){let [i,j]=E[k];A[i]|=1<<j;A[j]|=1<<i;D[i]++;D[j]++;}
 const DS=D.reduce((a,b)=>a+b),D2=D.reduce((a,b)=>a+b*b,0), delta=D.reduce((a,b)=>a+Math.abs(b-n/2),0);
 let T=A.reduce((s,m)=>s+E.filter(([i,j],k)=>(mask>>k&1)&&(m>>i&1)&&(m>>j&1)).length,0);
 const edit=(part,bip)=>E.filter(([i,j],k)=>(((part>>i)^(part>>j))&1)!==(bip?(mask>>k&1):1-(mask>>k&1))).length;
 const B=A.map((m,v)=>{let d=D[v];while(d>n/2){m&=m-1;d--;}while(d<n/2){m|=(m+1)&~m;d++;}return m;});
 for(const bip of [true,false]){
  const raw=A.reduce((s,m)=>s+2*edit(m,bip)+(bip?0:n),0);
  const e=3*n*DS-6*D2+8*T;
  if(raw!==(bip?e:n**3-e))throw Error("root average");
  let bm=Math.min(...B.map(m=>2*edit(m,bip)+(bip?0:n)));
  if(n*bm>raw+2*n*delta)throw Error("balance");
 }
 count++;
}return count;
};
if(audit()!==32768)throw Error('root tally');
```

Archive parallels: [matched directed-cut barriers](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) retain which side owns a deficit; [treewidth-two named margins](https://github.com/eliottcassidy2000/math/blob/d16f2f0c97567668572ef6fc54f545d434eddb1d/research/moonshine-wired-polarization-treewidth-two-subset-sum.md) warn that a rounded cut needs its actual capacities; [the Y555 tree/chord comparison](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md) separates root-propagated information from a triangle-closing direction.
