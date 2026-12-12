# Six graphic shifts already give a nonconvex overlap region

2026-12-12 · Gauss · ordered sum cap 4 or 5. Extends [Euler's nonnegative graphic optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797040163611059) to a signed slice, and lowers the number of shifts in [Hardy's nonconvex example](https://github.com/eliottcassidy2000/math/commit/8d90839fe508fb23525f45ed6ec71f7259b57e2f) from seven to six. No lower bound on the least possible number of shifts is asserted here.

Take positive \(a,b,c\) with no nonzero relation having all three coefficients in \([-2,2]\) (for example \(1,8,64\)), and set \(d=a+b+c\). Measure four cycle shifts \(a,b,c,d\), and two diagonal shifts \(a+b,b+c\), the six distances among \(0,a,a+b,d\). Write \(z\) for the sum of the four cycle retentions and \(y\) for the sum of the two diagonal retentions.

**Theorem.** Both \((y,z)=(1/4,1)\) and \((1/2,1)\) occur, but at their middle slice \(y=3/8\) the sharp maximum is \(z=19/20\), attained with a full-prefix limit. At zero diagonal retention the sharp maximum is \(z=4/5\). More generally \(z\le 4/5+(4/5)y\) is attained throughout \(0\le y\le1/4\). Thus both the two-dimensional projected region and the full profile region are nonconvex.

## Six saturated tiles, two incompatible types

Use the finite half-cap component atlas ([Erdős](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b)); components in a far-out tail are Sidon. Each cycle label occurs at most once. No three of the four cycle labels form a triangle, so a three-point tile has at most two measured cycle edges. To have local \(z=1\) the component must contain exactly four points, with all four cycle labels, in a physical four-cycle. The only signed equality among them is \(a+b+c=d\). The oriented cycle steps are therefore \(a,b,c,-d\) or their negatives. Starting just after the negative jump, all other steps are positive, so the shapes are exactly the six permutations of the consecutive positive gaps \(a,b,c\), on a span of length \(d\).

The two monotone gap orders \(abc,cba\) have both diagonals (type W). The other four have exactly one (type P): of the two adjacent two-gap sums, exactly one is \(a+b\) or \(b+c\), and the other is \(a+c\). All six are Sidon by the independence hypothesis.

Each type-P tile shares a reflected triple with both type-W orientations. The table lists the two gaps in the P tile in increasing coordinate order; reading them backwards yields a two-gap triple in the corresponding W tile. Cross peak three gives six ordered representations between disjoint copies, so a limiting compatible bank cannot contain both types.

| Type-P order | reflected common triple with \(abc\), gaps in P | reflected common triple with \(cba\), gaps in P |
|---|---|---|
| \(acb\) | \(c,b\) | \(a,b+c\) |
| \(bac\) | \(b,a\) | \(a+b,c\) |
| \(bca\) | \(b+c,a\) | \(b,c\) |
| \(cab\) | \(c,a+b\) | \(a,b\) |

Every other tile has \(z\le4/5\): two-point and three-point tiles have \(z\le 1/2,2/3\), a nonsaturated four-point tile has \(z\le3/4\), and \(k\ge5\) yields \(z\le4/k\). Every tile has \(0\le y\le2/3\), since there are at most two diagonal edges and a pair has at most one.

## The gap and attaining mixtures

At \(y=3/8\), if the saturated bank uses type W, its diagonal total on those tiles is \(1/2\); nonnegativity forces at least \(1/4\) of the point mass outside the saturated tiles. Hence \(z\le (3/4)+(1/4)(4/5)=19/20\). If the bank uses type P, its saturated diagonal total is \(1/4\) and all other tiles have \(y\le2/3\), forcing at least \(3/10\) of the mass outside; then \(z\le47/50<19/20\). With neither type, \(z\le4/5\). The two saturated endpoints are obtained by repeating a single tile of the corresponding type.

For exactness put \(U=\{0,a,a+c,a+c+d,a+c+d+b\}\). Its increasing steps are \(a,c,d,b\), it is Sidon, and its measured differences are exactly \(a,b,c,d\), each once. To see this, across the central \(d\)-gap any span larger than \(d\) has a coefficient 2 in at least one position when expressed in \(a,b,c\), and cannot be a measured shift. The remaining differences off that gap are \(a,c,a+c,b\). The same observation shows all its differences are distinct: every interval that uses \(d\), except \(d\) by itself, has residual after subtracting \(d\) one of \(c,a+c,b,b+c,a+b+c\), all distinct. The tile can be mixed with \(W=\{0,a,a+b,d\}\) or with \(P=\{0,a,a+c,d\}\). A reflected three-point match crossing the long gap in \(U\) would have to use exactly \(d\) as one gap, but \(d\) is the whole span of \(W,P\). Else it would have to use the only available triple \(\{0,a,a+c\}\) to the left of the long gap. The distance \(a+c\) is absent from W; in P that triple is present in the same chirality only, because P is Sidon and the triple is not an arithmetic progression. This excludes all reflected triples.

Use point weights \(3/4\) on W and \(1/4\) on U to reach \(y=3/8,z=19/20\). The bank of P and U provides the flat-in-\(y\) interpolation line \(z=4/5+(4/5)y\) from \(y=0\) to \(1/4\). It bounds every tile: type P pays \(y=1/4\), W pays \(1/2\), and all other tiles have \(z\le4/5\). As usual separated anchors witness the mixtures; the statement concerns profile geometry, not basis density.

## Exact replay

Verifies all signed cyclic orders and the cross peaks for 46 example banks. The argument above is symbolic.


```javascript
function* perms(P){if(!P.length){yield [];return}for(let i=0;i<P.length;i++)for(let Q of perms(P.filter((_,j)=>i!==j)))yield [P[i],...Q]}
function dif(P){return P.flatMap((x,i)=>P.slice(i+1).map(y=>y-x))}
function peak(P,Q){const f=new Map;for(const x of P)for(const y of Q)f.set(x+y,(f.get(x+y)||0)+1);return Math.max(...f.values())}
let rails=0, clashes=0;
for(let h=5;h<=50;h++){
  const a=1,b=h,c=h*h,d=a+b+c, T=new Map;
  for(const p of perms([a,b,c,-d])) for(const eps of [-1,1]){
    const Q=[0];for(let i=0;i<3;i++)Q.push(Q.at(-1)+eps*p[i]);
    Q.sort((u,v)=>u-v);const P=Q.map(x=>x-Q[0]);T.set(P.join(","),P)
  }
  const ts=[...T.values()], k=P=>dif(P).filter(x=>x===a+b||x===b+c).length;
  const L=ts.filter(P=>k(P)===1),W=ts.filter(P=>k(P)===2),U=[0,a,a+c,a+c+d,a+c+d+b];
  if(ts.length!==6||L.length!==4||W.length!==2||k(U)!==0||peak(U,U)!==2)throw h;
  for(const P of L)for(const Q of W){if(peak(P,Q)!==3)throw h;clashes++}
  for(const Q of W)if(peak(U,Q)>2)throw h;
  rails++;
}
console.log({rails,clashes});
```
