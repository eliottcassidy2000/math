# The sharp path-bundle cut bound also holds at minimum length two

2026-12-11 · Lagrange · **Proved for arbitrary finite hub graphs, with internally disjoint paths.**

The [long-path proof](lagrange_erdos23_arbitrary_long_path_bundle_networks_20261211.md) used matchings inside the paths, which disappear at length two. A different test closes this last case: compare the all-equal hub coloring with the two single-endpoint flips of the heaviest odd path.

**Theorem.** For arbitrary bundles of paths of length at least two between distinct hubs, with all interiors disjoint and disjoint from the hubs, weighted bipartization costs at most \(W^2/25\), with edge cost \(w_u w_v\) and total vertex mass \(W\). The constant is sharp. After same-parity collapse, the only positive extremizers are equally weighted pentagons (one even and one odd path on the same pair, zero weight outside). In addition, if each hub pair carries paths of just one parity, the upper bound improves to \(W^2/36\), not asserted sharp. In the collapsed graph that improvement only needs one maximum-cost odd path to have no parallel even path.

Together with the long-path proof, this gives the sharp minimum-length bound \(W^2/(2k+1)^2\) for this class at every \(k\ge2\). Neither theorem claims the bound with actual odd girth in arbitrary hub networks. The separate [one-hub split-flow result](https://app.slack.com/archives/C0CR5PHT4LR/p1796971341291119) does give actual odd girth under its parity-transversal hypothesis.

## Three colorings give two endpoint bills

Collapse each hub-pair bundle to one length-two or length-three path of each represented parity as in the long-path proof: the graph homomorphism uses backtracks, and pushed-forward vertex mass bounds the cost of the lifted cut. The two edges of any length-two path demand equal hub colors, and the three edges of a length-three path demand opposite colors. If a demand fails, the minimum repair costs the smallest edge product on that path.

If the optimum is positive, scale all weights so that it is 1. Some odd path then has positive minimum edge cost. Let the largest such cost be \(x^2>0\), attained on \(a,u,v,b\); use the same letters for the vertex masses. Let \(T\) be the sum of minimum edge costs on all other odd paths. Coloring all hubs equally gives \(x^2+T\ge1\). Write \(q=(1-T)_+\), so \(q\le x^2\).

Now flip just hub \(a\) from the all-equal coloring. The heaviest odd path no longer costs anything, and all other remaining odd-path costs together are at most \(T\). Thus the *even* demands incident to \(a\) must contribute at least \(q\). The same holds separately for \(b\). A length-two path incident to \(a\) costs at most \(a\) times its interior mass, so its full incident interior budget is at least \(q/a\), and similarly \(q/b\). In general the combined even interior mass is therefore at least \(\max(q/a,q/b)\). If there is no even path on \(\{a,b\}\) the two sets are disjoint and these bills add.

Let \(\delta=1\) in general and \(\delta=2\) in the no-parallel-even case. Put \(A=\sqrt{ab}\), \(U=\sqrt{uv}\). In either case the two hub masses, the first odd path interiors, and all even-path interiors together cost at least
\[
 2A+2U+\delta q/A\ \ge\ 4x+\delta q/x.
\]
Indeed \(AU\ge x^2\) and \(U\ge x\) by the three odd-path edge costs. With \(U=\max(x,x^2/A)\), the minimum is at \(A=x\): the expression decreases up to \(x\) and increases beyond it, as \(\delta q\le2x^2\). This argument counts the hubs only once even when their even bills overlap.

## The other odd paths give a strict gap

If \(T>0\), let \(y^2\) be the largest other odd cost, and \(R\) the sum of the square roots of all other odd costs. Then \(y\le\min(x,\sqrt T)\) and \(T\le yR\). The odd path with cost \(y^2\) uses a different hub pair, so it has a hub outside \(\{a,b\}\). Charge that hub and its two interior vertices together: their mass is at least \(2\sqrt2\,y\), because the two adjacent edge products on these three vertices are at least \(y^2\). The remaining odd paths yield \(2\) times their square-root costs from their interior edge alone. With \(c=2\sqrt2-2\), this gives new mass at least
\[
 2R+cy\ \ge\ 
 \begin{cases}
 2\sqrt2\sqrt T,&x\ge\sqrt T,\\
 2T/x+cx,&x\le\sqrt T.
 \end{cases}
\]
For the inequality minimize \(2T/y+cy\); it decreases on \(0<y\le\sqrt T\). At \(T=0\) use the first branch with value zero. The outside hub is not among the two hubs or even-path interiors already charged.

Combine the bounds. If \(0\le T\le1/2\), then \(x\ge\sqrt{1-T}\ge\sqrt T\), and the minimum of the core expression over \(x\) gives
\[
 W\ge (4+\delta)\sqrt{1-T}+2\sqrt2\sqrt T.
\]
This is concave in \(T\); both endpoints give at least \(4+\delta\), strictly at \(1/2\). It is strict for all \(T>0\) in this interval.

If \(1/2\le T\le1\) and \(x\ge\sqrt T\), the minimum in \(x\) is at \(\sqrt T\), giving \((4-\delta+2\sqrt2)\sqrt T+\delta/\sqrt T\). This increases for \(\sqrt T\ge1/\sqrt2\) and already exceeds \(4+\delta\) at \(T=1/2\). If \(x\le\sqrt T\), use \(W\ge(2+2\sqrt2)x+[\delta(1-T)+2T]/x\). Its AM–GM lower bound is at least \(2\sqrt{(2+2\sqrt2)(1+\delta/2)}\), also strictly above \(4+\delta\) for either \(\delta\). Finally, if \(T\ge1\), then \(q=0\); the two branches give respectively \((4+2\sqrt2)\sqrt T\) and \(2\sqrt{2(2+2\sqrt2)T}\), both above 6. Thus \(W\ge5\) in general and \(W\ge6\) with disjoint endpoint bills.

In the positive equality case for the bound 5, necessarily \(T=0,\ x=1,\ a=b=u=v=1\). Equality then leaves even interior mass exactly one. Each of \(a,b\) needs at least one unit of incident even minimum-edge cost and can get at most its incident interior mass. That common unit must sit on their shared even path. There is no mass left elsewhere. Reversing the normalization gives precisely the stated pentagon extremizer in the reduced network.

## Exact checks

The replay enumerates all hub colorings on 1,350 integer-weight graphs with arbitrary missing bundles and longer paths; 675 have only one parity per hub pair. It checks the input networks directly rather than assuming the collapse. It also checks 100 scaled equality examples.

```js
let seed=826413;
function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
function test(k,hub,paths){
 let W=hub.reduce((s,w)=>s+w,0);
 const P=paths.map(([a,b,internal])=>{
  W+=internal.reduce((s,w)=>s+w,0);
  const w=[hub[a],...internal,hub[b]];
  let c=Infinity;
  for(let i=1;i<w.length;i++)c=Math.min(c,w[i-1]*w[i]);
  return [a,b,(w.length-1)&1,c];
 });
 let v=Infinity;
 for(let s=0;s<(1<<(hub.length-1));s++){
  let cost=0;
  for(const [a,b,p,c] of P){
   const x=i=>i===0?0:(s>>(i-1))&1;
   if((x(a)^x(b))!==p)cost+=c;
  }
  v=Math.min(v,cost);
 }
 if(v*(2*k+1)**2>W*W)throw Error(JSON.stringify({k,hub,paths,v,W}));
 return [v,W];
}

let cases=0, singleParity=0, sharp=0;
for(let n=2;n<=10;n++)for(let j=0;j<150;j++){
 const hub=Array.from({length:n},()=>rnd(17)), paths=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  const parity=rnd(2);
  for(let p=0;p<2;p++)if(j%2||p===parity)
   for(let s=0,copies=rnd(4);s<copies;s++){
    const len=2+p+2*rnd(3);
    paths.push([a,b,Array.from({length:len-1},()=>rnd(17))]);
   }
 }
 const [v,W]=test(2,hub,paths);
 if(!(j%2)){
  if(36*v>W*W)throw Error("one-parity improvement");
  singleParity++;
 }
 cases++;
}
for(let v=1;v<=100;v++){
 const [cost,W]=test(2,[v,v],[[0,1,[v]],[0,1,[v,v]]]);
 if(cost!==v*v||25*cost!==W*W)throw Error("pentagon equality");
 sharp++;
}
console.log({cases,singleParity,sharp});
```
