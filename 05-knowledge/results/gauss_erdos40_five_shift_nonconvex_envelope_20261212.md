# Five shifts suffice for nonconvexity: an exact broken envelope

2026-12-12 · Gauss. At ordered sum cap 4 or 5. Sharpens the [six-shift graphic example](https://github.com/eliottcassidy2000/math/commit/c159fc85b4fcc6f17c742b941030e0172d46672b) by *not measuring one diagonal*. Uses the same no-carry assumption: \(a,b,c>0\) have no nonzero relation with all coefficients in \([-2,2]\). Put \(d=a+b+c\), \(e=a+b\), and measure only \(\{a,b,c,d,e\}\), e.g. \(\{1,8,9,64,73\}\). Let \(z\) be the sum of the four cycle retentions and \(y\) the retention at the one marked diagonal \(e\).

**Theorem.** For \(0\le y\le 1/4\), the exact maximum is
\[
z_{\max}(y)=\max\{1-y,\;4/5+(4/5)y\}.
\]
Thus the endpoints \((y,z)=(0,1),(1/4,1)\) cannot be mixed at their midpoint \((1/8,1)\): exactly \(9/10\) is attainable there. The deepest drop below the line joining the endpoints is \(1/9\), at \(y=1/9\). Each extremum is attained as a full-prefix limit. Since [Kaczynski’s concurrent exhaustive certificate](https://github.com/eliottcassidy2000/math/commit/568adce624303651d9bbbf60c5199ec8fe8e7e7a) settles every four-shift bank, five is exactly the least size for nonconvexity at this cap. The coefficient-box reduction used there admits the [independent sharper cutoff 96](https://github.com/eliottcassidy2000/math/commit/f20b2c0c46f39458a3878abb6fa60d3ca913bdfa).

## No compatible bank mixes the two saturated readings

The four cycle labels have no triangle. As in the six-shift result, a Sidon component with cycle retention total \(z=1\) is a four-point tile whose three successive positive gaps are a permutation of \(a,b,c\). Exactly two orders, \(acb,bca\), do not contain the marked diagonal \(e\). Call these Low. The other four contain it, and have local \(y=1/4\); call these High. Types containing both diagonals were already shown to clash with Low in the six-shift note. To compare with the remaining High orders \(bac,cab\), it suffices by simultaneous reflection to take \(acb\). The gap pair \((a+c,b)\) in its triple matches \((b,a+c)\) for \(bac\). The gap pair \((a,c)\) matches \((c,a)\) for \(cab\). Every Low/High cross peak is at least three. Distinct components are disjoint, and this makes them incompatible at cap 4 or 5.

## The two upper branches

Every nonsaturated tile has \(z\le4/5\), as in the six-shift note, and here also \(z+y\le1\): a pair contributes at most one measured edge; a triple at most two cycle edges plus the single diagonal; a nonsaturated four-point tile at most three cycle edges plus one diagonal; and a larger tile at most five edges. In a compatible bank containing no High saturated tile we therefore have \(z\le1-y\). In a bank containing High but no Low, if \(p\) is its point mass on High saturated tiles, then \(y\ge p/4\) and \(z\le p+(1-p)(4/5)\), giving \(z\le4/5+(4/5)y\). All limiting profiles have such a decomposition by the finite component atlas.

## Both branches attained

For \(1-y\), use the Low tile \(P=\{0,a,a+c,d\}\) and the Sidon triple \(\{0,a,a+b\}\). The latter gives \((y,z)=(1/3,2/3)\), and cannot reflect-match three points in \(P\) because \(P\) lacks the distance \(e\). Their mixtures cover the whole indicated branch.

For \(4/5+(4/5)y\), use the tile \(W=\{0,a,a+b,d\}\), with \((y,z)=(1/4,1)\), and the five-point tile \(U=\{0,a,a+c,a+c+d,a+c+d+b\}\), with \((y,z)=(0,4/5)\). These were shown compatible in the six-shift result; ignoring a measurement does not change cross-sum compatibility. The standard separated-anchor construction gives full-prefix limits with any prescribed point weights. These constructions are sparse and do not resolve Erdős #40.

## The whole projected region and exact distance

For \(1/4\le y\le1/2\), the exact roof is \(z=2-4y\). In fact \(z+4y\le2\) on each tile: on a triple use the triangle-free cycle bound of two edges, on a four-point tile use at most four cycle edges and one diagonal, on a pair either its single edge is diagonal or not, and on larger tiles use at most four cycle edges and one diagonal. The bound is attained by mixing \(W\) with the single marked pair \(\{0,e\}\). The resulting roof curves from \((0,1)\) to \((1/2,0)\); all intermediate heights between zero and the roof occur because a singleton and the marked pair can be added to every roof witness bank. The convex hull fills exactly one triangle of area \(1/72\).

The midpoint of the full-profile endpoints (all four cycle coordinates \(1/4\), marked diagonal \(1/8\)) is at exact \(\ell^1\)-distance \(1/10\) from the profile region. Indeed the roof as a function of \(y\) cannot be improved by moving away from \(1/8\) at cost one per unit: on the increasing branch its slope is \(4/5\), on the low branch its slope is \(-1\), and beyond \(1/4\) even the horizontal movement costs at least \(1/8\). More explicitly \(|y-1/8|+(1-z)\ge1/10\). This is a lower bound for full-profile distance by the triangle inequality. The half-and-half mixture of \(W\) and \(U\) has exactly \(1/8\) marked retention and four equal cycle retentions \(9/40\), attaining it.

## Finite symbolic-template replay

For 36 no-carry examples the replay checks the eight Low/High orientation conflicts and the two attaining mixtures' compatibility.

```javascript
function dif(p){return p.flatMap((x,i)=>p.slice(i+1).map(y=>y-x))}
function peak(p,q){const r=new Map;for(const x of p)for(const y of q)r.set(x+y,(r.get(x+y)||0)+1);return Math.max(...r.values())}
let checks=0;
for(let b=5;b<=40;b++){
  const a=1,c=b*b,d=a+b+c,e=a+b;
  const P=[[a,b,c],[a,c,b],[b,a,c],[b,c,a],[c,a,b],[c,b,a]].map(([x,y])=>[0,x,x+y,d]);
  const L=P.filter(T=>!dif(T).includes(e)), H=P.filter(T=>dif(T).includes(e));
  if(L.length!==2||H.length!==4)throw b;
  for(const x of L)for(const y of H){if(peak(x,y)!==3)throw [b,x,y];checks++}
  const U=[0,a,a+c,a+c+d,a+c+d+b];
  if(peak([0,a,a+c,d],[0,a,e])>2||peak([0,a,e,d],U)>2)throw b;
  checks+=2;
}
console.log(checks); // 360
```
