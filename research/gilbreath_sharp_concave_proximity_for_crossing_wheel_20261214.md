# Sharp wheel proximity for separable concave scores

The [linear proximity cut](https://github.com/eliottcassidy2000/abstract-structures/blob/87f6ac5db8732456c729b9618021533d113c88bb/cards/marked-ray-escape/gilbreath-wheel-mixed-objective-proximity-cut.md) gives another route beside the [periodic threshold network](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md). The proximity argument works for nonlinear separable concave scores, and its integer bound is sharp.

Fix a radius and any crossing difference bounds with integer constants. Anchor prefix x_0=0 and write n for the number of prefix vertices including the anchor. The physical radius makes the integer set bounded. Let f(x)=Σ_i f_i(x_i), with nonincreasing discrete first differences for each f_i. Choose **any integer unmarked maximizer** x, ignoring the wheel. If the wheel allows a solution, some marked maximizer y satisfies

    max_i |y_i−x_i| ≤ (n−1)(W−1).

In fact this holds separately inside each feasible residue word, since the proof never changes any residue. For the usual single linear score it sharpens the proximity constant; it also permits clipped deficits and penalties for departing from marked prefix heights.

## Cut exchange

Among marked maximizers choose y minimizing Σ_i |y_i−x_i|. Sort the distinct differences d_i=y_i−x_i, one of which is d_0=0. Suppose there is a gap at least W on the nonnegative side, with upper set S. Then every i∈S has d_i≥W. Modifying y to y−W·1_S stays feasible: only bounds entering S tighten, and each has at least W slack because x satisfies that bound and the differences across the cut differ by at least W. The residue word stays identical.

The unmarked x+1_S also stays feasible. Only bounds leaving S tighten; each has at least one unit slack at x because the reverse comparison with feasible y gave at least W. Unmarked optimality therefore yields

    Σ_(i∈S) [f_i(x_i+1)−f_i(x_i)] ≤ 0.

By discrete concavity, each of the W unit increments removed from y_i is no larger than the corresponding increment at x_i+1. Their sum across S is nonpositive, so y−W·1_S is no worse and is strictly closer. For a gap on the nonpositive side apply the same argument to −x,−y and the concave functions f_i(−t). Thus all adjacent distinct differences are at most W−1. Since zero is among them, the claimed bound follows.

**Sharpness.** Impose x_i≥x_(i−1) with 0≤x_i≤(n−1)(W−1), and maximize −Σ_i x_i. The unmarked maximizer is identically zero. On the wheel prescribe residue −i mod W at index i. The least—and thus optimal—marked vector has i-th coordinate i(W−1); its final coordinate attains the bound. Subtracting a small discrete convex penalty would also give strictly concave examples without changing these endpoints.

## One finite min-cut, not a search over phase words

For an explicit separable piecewise-linear concave score with integer breakpoints, an integer unmarked maximizer is obtainable by an LP: linearly interpolate each f_i, represent its hypograph by the affine pieces, and maximize their sum. Given an optimal real x, shared-phase rounding floor(x_i+θ) preserves the integer difference bounds. The expected rounded score is the interpolated score, so a fractional-breakpoint sweep finds an optimal integer anchor.

Inside the box of radius (n−1)(W−1) around this anchor, order the admissible heights for each variable. A threshold node represents that a coordinate has reached one of those heights. Prefix implications fix the threshold order; a difference bound sends each active threshold at the tail to the first sufficient allowed height at the head, or forbids the threshold if no such height exists. Include the implications from the always-active lowest levels. A threshold's weight is the score increment from the preceding allowed height. The largest-weight closed set gives the best marked score; a source/sink cut with reward arcs and hard implication arcs finds it. The graph has O(n²W) nodes and polynomially many edges independent of the numerical height widths. This optimizes one score at a fixed radius, including arbitrary wheel holes. It is not the exact-attainment test for a prescribed interior score, a symbolic nonlinear radius inverse, or a consecutive-prime realization theorem.

Replay: 2,048 exact enumerations of concave unmarked and wheel-restricted maxima, then 512 flat-region stress fixtures with 45,733 actual improving-distance exchanges. Exhaustive checks include non-flat scores. The proof above, rather than the finite cases, gives the sharp window.

```js
let seed=1033;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
function squeeze(x,y,E,W,f){
 const score=z=>z.reduce((s,v,i)=>s+f(i,v),0);
 const ok=z=>E.every(([u,v,c])=>z[v]-z[u]>=c);
 const target=score(y);let moves=0;
 for(;;){
  const ds=[...new Set(y.map((v,i)=>v-x[i]))].sort((a,b)=>a-b);
  let i=1;while(i<ds.length&&ds[i]-ds[i-1]<W)i++;
  if(i===ds.length)break;
  const hi=ds[i]>0,step=hi?-W:W;
  const y1=y.map((v,j)=>v+((hi?v-x[j]>=ds[i]:v-x[j]<=ds[i-1])?step:0));
  if(!ok(y1)||score(y1)!==target||y1[0]!==0)throw Error("exchange");
  y=y1;moves++;
 }
 return [y,moves];
}
function proximityTest(){
 let checks=0,moves=0;
 for(let t=0;t<2048;t++){
  const n=3+R(2), W=2+R(4), w=Array.from({length:n},()=>R(11)-5);
  const C=w.map(()=>R(13)-6), P=w.map(()=>1+R(4));
  const f=(i,j)=>j*w[i]-P[i]*Math.abs(j-C[i]);
  const v=[0,...w.slice(1).map(()=>R(13)-6)],E=[];
  for(let j=1;j<n;j++)E.push([0,j,-8],[j,0,-8]);
  for(let j=0;j<8;j++){const u=R(n),i=R(n);E.push([u,i,v[i]-v[u]-R(9)]);}
  const A=w.map((_,i)=>new Set([((v[i]%W)+W)%W,...Array.from({length:W},(_,j)=>j).filter(()=>R(2))]));
  let x,y,best=-Infinity,marked=-Infinity,p=[0];
  function rec(i,s){
   if(i===n){
    if(s>best){best=s;x=p.slice();}
    if(s>marked&&p.every((z,j)=>A[j].has(((z%W)+W)%W))){marked=s;y=p.slice();}
    return;
   }
   for(let z=-8;z<=8;z++){
    p[i]=z;
    if(E.every(([u,v,c])=>Math.max(u,v)>i||p[v]-p[u]>=c))rec(i+1,s+f(i,z));
   }
  }
  rec(1,f(0,0));
  const [z,m]=squeeze(x,y,E,W,f);
  if(z.some((a,i)=>Math.abs(a-x[i])>(n-1)*(W-1)))throw Error("distance");
  checks++;moves+=m;
 }
 console.log({checks,moves});
}
proximityTest();
let stressMoves=0;
for(let t=0;t<512;t++){
 const W=2+R(7),n=2+R(6),B=250+t,y=[0],x=Array(n).fill(0),E=[];
 for(let j=1;j<n;j++){y.push(1+R(B));E.push([0,j,0],[j,0,-B]);}
 const f=(i,v)=>-Math.max(0,-v,v-B);
 const [z,m]=squeeze(x,y,E,W,f);
 if(z.some((v,i)=>v<0||v%W!==y[i]%W||v>(n-1)*(W-1)))throw Error("stress");
 stressMoves+=m;
}
console.log({stress:512,stressMoves});

```
