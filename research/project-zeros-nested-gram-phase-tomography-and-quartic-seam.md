# Nested-grid covariance recovers phase signs up to exact component reflections

The [common-shift covariance law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87a62107c0c6cfb4495262427c56315785e28948/sources/project-zeros-common-shift-rounding-covariance-actual-lean-step.md) turns the one-object metric comparison [w559687](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06609.lean#L29-L54) into an exact **inverse test** on a proposed nested common-shift chart. It does not show that the source's local prime comparisons have one input law.

Let the known positive widths satisfy δ_i | δ_(i+1) in the sense of an integer ratio. Let a_i be the *effective* origin: the marked origin for centered floor error, and the marked origin minus δ_i/2 for nearest-grid error. These are considered modulo their own widths. Use a uniform shared shift on the largest grid's period and normalize each centered error to have variance one. The off-diagonal covariance at i<j is
```
G_ij = (6δ_i/δ_j) B₂( frac((a_j−a_i)/δ_i) ),
B₂(x)=x²−x+1/6.
```
Here we used the conditional CRT formula on the actual divisibility chain. With floor rounding the deterministic biases have been subtracted; the second moments are obtained from the source distance read by polarization on the same input law.

## Exactly what the Gram forgets

Translate all origins so a_n=0. The n−1 comparisons with the terminal grid recover u_i∈[0,δ_i/2], the circular distance of a_i from zero. Indeed B₂ falls strictly as the circular distance ranges from zero to one half. Each remaining unknown is a sign: a_i=σ_i u_i modulo δ_i. If u_i is zero or a half-width there is no actual sign choice; omit that vertex.

Join two active indices i<j exactly when u_j is **not** an integer multiple of δ_i/2. On this edge the covariance reveals σ_iσ_j. In fact put A=u_i/δ_i and B=dist(u_j/δ_i,ℤ). The absolute difference of the two possible normalized covariance reports is exactly
```
12(δ_i/δ_j) min(A,B) · (1−2 max(A,B)).
```
To see this set x=|A−B| and y=min(A+B,1−A−B). The gap is 6(δ_i/δ_j)(y−x)(1−y−x); in both cases the product is 2 min(A,B)(1−2 max(A,B)). If reduction of u_j modulo δ_i wraps its chosen sign, this changes which report means plus, not the gap; the recovered u_j tells the decoder which convention applies. Nonedges genuinely reveal nothing about the sign product. Inactive coarser vertices likewise cannot add a sign read, since every finer half-width divides theirs.

Thus after fixing the terminal origin the Gram fiber consists **exactly** of independent reflections of the connected components of this named graph. With c components there are 2^c tuples modulo common translation (one tuple if no signs are active). A forest gives a complete set of sign reads after the terminal comparisons, and fewer pair reads cannot work: they leave at least one component disconnected, allowing a nontrivial reflection there. If a component is isolated, no pair read can resolve its sign. The edge margin is explicit, so a bounded error of less than half that margin preserves its sign test.

Among the earlier active vertices of a given j, its neighbors form a suffix, because divisibility by δ_i/2 is inherited by every finer width. Edges therefore span whole intervals inside connected components, although reading just consecutive pairs need not give a spanning forest. A new vertex can merge multiple previously disconnected components by meeting their suffixes.

## The higher-order seam really exists

For a dyadic ladder set u_i=δ_i/4 for every nonterminal row. Every earlier half-width divides each coarser u_j; all sign vertices are isolated. The Gram is blind to all 2^(n−1) phase tuples. Even absolute equality of all covariances need not mean equality of the joint rounding law up to global reflection.

An exact example uses widths (4,8,16), effective origins (1,2,0) and (1,−2,0), and centered ramp errors e_i=((θ−a_i) mod δ_i)−δ_i/2, with θ uniform on [0,16). All covariances agree by the graph rule, but **E[e₁e₂e₃²] is 47/60 versus −433/60**. That fourth moment is invariant under a simultaneous reflection of all centered ramps, so it detects a genuine relative-component phase, not just the overall reflection gauge. It is an example of what a higher ordered read could measure if the arithmetic comparison supports such an observable; no such arithmetic read is assumed.

This extends the [half-step block result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/362b46d428c866c49ad4384e53e2f0fc55490357/sources/project-zeros-half-step-dyadic-stability-exact-blocks.md) and [sign-cut probes with known magnitudes](https://github.com/eliottcassidy2000/math/blob/dce50af5db92df70a95a20fefb9f88e33489329e/research/hardy-shtuka-common-origin-pair-probes-cut-code.md): here the probes themselves have a geometry-imposed availability graph and a computable margin, and a quartic read can beat the pair ceiling. It remains a scalar common-chart test.

## Integer replay

The first part checks the exact information fibers and gaps on nested dyadic, mixed-ratio, and equal-width examples. The second integrates the quartic piecewise on an integer partition; each term is multiplied by 60 before integration.
```js
function audit(){

const at=(a,m)=>{let r=((a%m)+m)%m;return Math.min(r,m-r);};
const num=(a,b,w)=>{const d=at(a-b,w); return 6*d*d-6*w*d+w*w;};
let checks=0,cases=0;
for(const widths of [[8,16,32,64,128],[8,24,48,192,384],[8,8,16,48,48],[8,32,96,480,960]]){
 let seed=371;
 for(let t=0;t<512;t++){
  const u=widths.map((w,i)=>i===widths.length-1?0:((seed=Math.imul(seed,1664525)+1013904223)>>>0)%(w/2+1));
  const live=u.flatMap((x,i)=>x>0&&2*x<widths[i]?[i]:[]),E=[];
  for(const j of live){
   let start=false;
   for(const i of live.filter(i=>i<j)){
    const w=widths[i],a=u[i],b=at(u[j],w);
    const g=2*b!==0&&2*b!==w;
    if(start&&!g)throw Error("suffix");
    start||=g;
    if((num(a,u[j],w)===num(a,-u[j],w))===g)throw Error("edge");
    const delta=num(a,u[j],w)-num(a,-u[j],w);
    if(Math.abs(delta)!==12*Math.min(a,b)*(w-2*Math.max(a,b)))throw Error("margin");
    if(g)E.push([i,j]);checks++;
   }
  }
  const Eall=[];for(let i=0;i<u.length;i++)for(let j=i+1;j<u.length;j++)Eall.push([i,j]);
  const fs=new Map(),gs=new Map();
  for(let m=0;m<1<<live.length;m++){
   const p=u.slice();live.forEach((i,k)=>{if(m>>k&1)p[i]=-p[i];});
   const f=Eall.map(([i,j])=>num(p[i],p[j],widths[i])).join();
   const g=E.map(([i,j])=>Number((p[i]>0)===(p[j]>0))).join();
   if((fs.has(f)&&fs.get(f)!==g)||(gs.has(g)&&gs.get(g)!==f))throw Error("fiber");
   fs.set(f,g);gs.set(g,f);
   cases++;
  }
 }
}
return {checks,cases};

}
const A=audit();if(A.checks!==7994||A.cases!==21782)throw Error("fiber replay");

function quartic(O){
const W=[4,8,16],L=16,B=new Set([0,L]);
for(let i=0;i<3;i++)for(let a=((O[i]%W[i])+W[i])%W[i];a<L;a+=W[i])B.add(a);
const cuts=[...B].sort((a,b)=>a-b);let E=0;
for(let h=0;h+1<cuts.length;h++){
 const a=cuts[h],D=cuts[h+1]-a;
 let poly=[1];
 for(let i of [0,1,2,2]){
  const v=((a-O[i])%W[i]+W[i])%W[i]-W[i]/2;
  const p=Array(poly.length+1).fill(0);poly.forEach((c,j)=>{p[j]+=v*c;p[j+1]+=c});poly=p;
 }
 E+=poly.reduce((z,c,j)=>z+c*D**(j+1)*(60/(j+1)),0);
}
return E/L;
}
if(quartic([1,2,0])!==47||quartic([1,-2,0])!==-433)throw Error("quartic");

```
