# An anchored height reconstructs all finite marked linear ranks

Source: [CP-108, Two height laws for shtukas over Spec Z](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex), specifically its linear-rank setting, realization of tests by scalar matrices, height integral, and disjoint-chain translation. Results below are deductions in that setting. We use the achromatic zero path (strictness and its zero score law give the full cut at b≤0 and the zero cut at b>0). No Lean build or arithmetic existence claim is involved.

## Differential reconstruction

Take an ordinary system of columns defining S(b)=sum_i v_i F(x_i)^(b−β_i) in W^r. For a fixed marked K-subspace B≤K^r, add any basis of B as zero-path columns, all shifted by t. Write H_B(t) for the resulting height. When B=K^r the system now spans even if the original columns do not. For partial B assume the combined system spans, or work in the row space that it spans after an invertible change of coordinates. Write B_W for the image of the basis-columns acting on W.

For s<t the difference of heights is exactly
```
H_B(t) − H_B(s) = ∫_s^t [rank(S(b)+B_W) − rank S(b)] db .
```
The reference terms cancel; the two rank profiles differ only on (s,t]. The two rank terms are left-continuous, so the left derivative is the integrand at t, including atoms. In particular
```
rank S(t) = r − H'_(K^r)^−(t),
rank(S(t) ∩ B_W) = dim_K B − H'_B^−(t).
```
The latter follows by modularity. Setting t=0 and β_i=−a_i reads arbitrary named thresholds, not just one simultaneous cut.

More generally CP-108 represents any finite linear test as E=D'∩ker A followed by a projection C, with D' a product of inputs and free copies. Its rank is rank([A;C]D')−rank(A D'). Each image of the product is a span of indexed column images, so two full-row anchors and a difference of left derivatives give the exact rank of the test. Thus **closure under adding fixed zero-path columns** turns the family of scalar heights into a complete invariant of the ranks of all finite marked linear tests. No isomorphism of the ambient objects, functor between places or reduction map follows. The relevant reverse-engineering test for a specific Lean definition is whether it admits these *anchored* systems with independently shiftable zero columns; unaugmented heights need not carry the same information. If the row space of the original system is fixed, the full anchor can be taken in that row space.

## Anchor versus common Gaussian transport

Let a common centered Gaussian G of variance σ² be added to the original paths on a disjoint support, while the anchor is left fixed. CP-108's translation identity makes the first rank statistic the convolution R_σ(t)=E rank S(t−G). Moving the anchor by the same path would instead remove all dependence on that common shift by the source's invariance theorem. For an approximate height with two evaluations each accurate to η, the backward difference over h gives a rank estimate at t with error at most
```
2η/h + r h/(2σ sqrt(2π)).
```
Indeed the total variation of the monotone unsmoothed rank profile is at most r and the Gaussian density is bounded by 1/(σ sqrt(2π)), so the smoothed rank is Lipschitz with this constant times r. With no smoothing the test reads the backward average and is exact when the rank is constant on the interval. A finite height-error bound alone does not resolve an unseparated atom.

## Pair ranks versus a joint rank, with a literal finite example

In W=F₂³, normalize dimension by three. Compare three paths whose positive cut lines are (e₁,e₂,e₁+e₂) with (e₁,e₂,e₃). Use scores 1 on the line and 0 on its complement quotients. All pair-cut ranks (including sums and intersections) agree at every threshold. In one output row summing the three columns, the joint ranks on 0<t<1 are 2/3 and 1. With the fixed full-row anchor the respective heights are t+(1−t)·2/3 and 1, and the left derivatives are 1/3 and 0. This is an ordinary flag example illustrating the measurement, not an instance asserted to satisfy all Ulam axioms.

## Replay

The script compares the left difference with the exact added rank in 23,000 off-jump examples in finite binary vector spaces. For replay only, ranks and heights are multiplied by dim W.
```js
function basis(a){const p={}; for(let x of a){while(x){let i=31-Math.clz32(x); if(p[i])x^=p[i];else{p[i]=x;break;}}}return Object.values(p);}
let seed=2107;const draw=m=>(seed=(Math.imul(1664525,seed)+1013904223)>>>0)%m;
let checks=0;
for(let z=0;z<1000;z++){
 const d=1+draw(3),r=1+draw(3),m=1+draw(7),v=[];
 for(let i=0;i<m;i++){
  const c=1+draw((1<<r)-1),w=basis(Array.from({length:d+1},()=>draw(1<<d)));
  const map=x=>{let out=0;for(let j=0;j<r;j++)if(c>>j&1)out^=x<<(d*j);return out;};
  v.push(...w.map(x=>[map(x),draw(21)-10]));
 }
 const marks=basis(Array.from({length:r},()=>draw(1<<r)));
 const M=marks.flatMap(c=>Array.from({length:d},(_,j)=>{let out=0;for(let i=0;i<r;i++)if(c>>i&1)out^=1<<(i*d+j);return out;}));
 const k0=basis(v.map(x=>x[0]).concat(M)).length;
 function height(t){
  const w=v.concat(M.map(x=>[x,t])), pts=[...new Set([t,0,...w.map(e=>e[1])])].sort((a,b)=>a-b);
  let sum=0;for(let i=0;i+1<pts.length;i++){
   const u=(pts[i]+pts[i+1])/2;
   sum+=(pts[i+1]-pts[i])*(basis(w.filter(e=>e[1]>=u).map(e=>e[0])).length-(u<0?k0:0));
  }
  return sum;
 }
 for(let j=-11;j<=11;j++){
   const t=j+0.5, U=v.filter(e=>e[1]>=t).map(e=>e[0]);
   if(4*(height(t)-height(t-0.25))!==basis(U.concat(M)).length-basis(U).length)throw Error('rank derivative');
   checks++;
 }
}
console.log(checks);
```
