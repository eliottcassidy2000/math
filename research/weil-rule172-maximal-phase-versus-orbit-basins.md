# Rule 172: the most popular phase need not belong to the most popular orbit

Use the [indexed ring fiber products](https://github.com/eliottcassidy2000/math/blob/101b54ecc8606715ec1459143c717b00ae80cb94/research/fermat-rule172-ring-attractor-gap-fibers.md). In the moving sector, a nonempty zero-gap list (d_i) has single-phase fiber ∏w(d_i), where d_i≥3 and w(d)=floor((d−1)/2). The orbit basin is this fiber times the minimal spatial period. These measure different things even on the very same ring.

For n≥52, write n=7q+r, 0≤r≤6. Let B(n) be the largest indexed fiber among moving targets with at least one zero. It is 3^q when r=0. For r≠0 it is p·3^(q−t) from the table, by padding the indicated gaps with sevens. For r=0 the row shown is instead the best correction **subject to having a gap different from seven**.

| r | Non-seven gaps | p | t |
|---|---|---:|---:|
| 0, nonuniform only | 5,9 | 8 | 2 |
| 1 | 9,9,9,9 | 256 | 5 |
| 2 | 9 | 4 | 1 |
| 3 | 9,9,9,9,9 | 1024 | 6 |
| 4 | 9,9 | 16 | 2 |
| 5 | 5 | 2 | 0 |
| 6 | 9,9,9 | 64 | 3 |

The largest **phase-free moving orbit basin** equals nB(n) when r≠0, and n·8·3^(q−2) when r=0. In particular, when seven divides n, the largest phase fiber has all gaps seven and period seven. In the largest orbit basin the gaps 5 and 9 break that repetition, reducing each phase's fiber by a factor 8/9 but giving period n. The all-one target is a fixed point and its exceptional fiber of size at most three cannot affect these comparisons.

## Finite certificate with unbounded width

For every d≥12 the replacement d→(7,d−7) does not decrease the product: 3w(d−7)≥w(d). If d=2k+2 this is 3(k−3)≥k; if d=2k+1≥13 it is 3(k−4)≥k. The only equality in this range is d=13, whose replacement still has a non-seven gap. Thus a maximizing product has a representative with all d≤11. For these lengths w(d)^7<3^d strictly unless d=7. A string of non-seven gaps whose total is zero modulo seven can be replaced by sevens to strictly increase the product. For r≠0 all such strings are forbidden in an optimum, and for r=0 with the nonuniform requirement only the full list can be zero-sum. The prefix sums modulo seven then show it suffices to try at most seven non-seven gaps. Their order does not affect the product.

The exact finite comparison is of p/3^t, never of logarithms. Each maximizing row fits for n≥45. For the orbit result at n≥52, each listed nonuniform multiset has both a seven and a non-seven gap. Place all the sevens together as one block. The cyclic gap word then has a unique transition from seven to a non-seven, so no nontrivial rotation fixes it, and the ring's spatial period is n. Every orbit has period at most n. For r=0 the only uniform-seven candidate has orbit basin 7·3^q, less than the displayed nonuniform value because 8n>63.

In the frozen sector the widest basin instead has **one** final 1, with size F_n−1. For a,b≥3, the Fibonacci addition formula implies F_(a+b)−1>(F_a−1)(F_b−1), so merging any two gaps strictly increases the frozen product. Thus the positive-density most-popular moving phase (all gaps seven when possible) is not a proxy for the most-popular frozen target, which has density 1/n.

```js
const ds=[3,4,5,6,8,9,10,11], opt=Array(7).fill(null);
function walk(j,s,p,a){
 if(a.length){
  const r=s%7,t=(s-r)/7,o=opt[r];
  if(!o||p*3n**BigInt(o.t)>o.p*3n**BigInt(t))opt[r]={p,t,a};
 }
 if(a.length===7)return;
 for(let k=j;k<ds.length;k++){
  const d=ds[k];
  walk(k,s+d,p*BigInt(Math.floor((d-1)/2)),[...a,d]);
 }
}
walk(0,0,1n,[]);
const got=opt.map(({p,t})=>[String(p),t]);
if(JSON.stringify(got)!==JSON.stringify([["8",2],["256",5],["4",1],["1024",6],["16",2],["2",0],["64",3]]))
 throw Error("residue table");
const B=[1n],E=[0n];
for(let n=1;n<=500;n++){
 B[n]=E[n]=0n;
 for(let d=3;d<=n;d++){
  const k=BigInt(Math.floor((d-1)/2)),b=k*B[n-d],e=k*(d===7?E[n-d]:B[n-d]);
  if(b>B[n])B[n]=b;if(e>E[n])E[n]=e;
 }
 if(n>=45){
  const r=n%7,{p,t}=opt[r],test=p*3n**BigInt((n-r)/7-t);
  if(r===0 ? E[n]!==test||B[n]!==3n**BigInt(n/7) : B[n]!==test)
   throw Error("independent unrestricted recurrence: "+n);
 }
}
```

Archive lenses: the [rooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates the marked phase from its quotient; the [prime-wheel two-loss construction](https://github.com/eliottcassidy2000/math/blob/a6315ec8d251d4f09f82b5c417dc8c822344fd55/research/weil-gilbreath-two-loss-all-prime-wheel-depth-eleven.md) keeps a finite residue register while moving an unbounded global parameter; and [whole-shore capacity](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) distinguishes an aggregate optimum from realizability with the required marks. Here the single block is the additional realizability witness. None of the Rule 172 conclusions transfers to actual prime gaps or the Rule 30 center column.
