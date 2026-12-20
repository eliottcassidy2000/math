# The pair-constrained Gilbreath diamond has a width-free exact support

[Shannon's pair-constrained diamond](https://github.com/eliottcassidy2000/math/blob/36f1df20931a65612653864015af5dcca4bf40c0/research/shannon-gilbreath-pair-transport-constrained-diamond-audit.md) maximizes ||a−b|−|c−b|| by enumerating allowed values of b. The center can be **eliminated exactly**. The whole support, not just its upper bound, is the union of at most twelve stride-two or stride-four progressions. The number of arithmetic operations is independent of all three widths and the numerical caps.

Write a=2A+α, b=2B+β, c=2C+γ with the parities held fixed. Use U=A−B, V=C−B. The three coordinate boxes are equivalent to saying that the following three integer intervals share a common point B:

    [l_B,h_B],  [l_A−U,h_A−U],  [l_C−V,h_C−V].

For intervals this is equivalent to pairwise intersection. The result is precisely a lower and upper bound on each of U, V, U−V. In each of the four sign patterns for a−b and c−b, the sign restrictions and three transport caps are *also* bounds on these same three quantities, after rounding. Thus the constrained feasible set has the form

    u₀≤U≤u₁,    v₀≤V≤v₁,    w₀≤U−V≤w₁,

with integer endpoints and no hidden holes in this lattice hexagon. Intersect the last interval with [u₀−v₁,u₁−v₀]; reject emptiness.

When the signs agree, the diamond reads |2(U−V)+α−γ|, so one stride-two progression before reflection suffices. When they disagree, it reads |2(U+V)+α+γ−2β|. At a fixed w=U−V the sum S=U+V runs in step two from

    f(w)=2 max(u₀,v₀+w)−w   to   g(w)=2 min(u₁,v₁+w)−w.

For either parity of w, the allowed step-two intervals of S have that same parity. As w advances by two, each endpoint drifts by at most two, so the nonempty intervals overlap or are adjacent as progressions. Their union is obtained by minimizing f and maximizing g. Each requires only the allowed parity neighbors of one kink, clamped to the range: u₀−v₀ for f and u₁−v₁ for g. Thus the two w parities give two stride-four progressions after applying 2S+α+γ−2β, and each splits into at most two on absolute reflection. This proves the twelve-piece bound; equal residues may be combined further.

## What the missing register buys

Shannon's real prime witness has exact support {1,3} under its boxes and pair caps, agreeing with all 16 reported coarse completions. More generally the local projected support is **not necessarily a parity interval**: boxes {6}, {6,8,10}, {12}, with loose caps, have support {2,6}, not {2,4,6}. A next comparison to a fixed 4 is identically 2, whereas the parity hull would still permit 0. The two stride-four types remember exactly what is needed, without tracking all values of the shared center. This is exact for the pair-constrained local relaxation; representing the true input cone or combining separate cones may still require more information.

This is the shared-center gluing test in a new frame: pairwise interval overlap eliminates the translation, a two-residue Ferrers strip fills the allowed slices, and the parity register remembers the holes the scalar hull loses. It computes a gate bound and support, not an all-height reset.

## Replay

50,000 parity-box and cap fixtures against brute force, including 240 supports with genuine holes in their parity hull.

```js
console.log((()=>{function exact(L,H,C){const p=L.map(x=>x%2),l=L.map((x,i)=>(x-p[i])/2),h=H.map((x,i)=>(x-p[i])/2),F=[];
function iv(i,j,min,max){let d=p[i]-p[j];return [Math.max(l[i]-h[j],Math.ceil((min-d)/2)),Math.min(h[i]-l[j],Math.floor((max-d)/2))]}
function reflect(a,b,s){if(a<0){let z=Math.min(b,a+s*Math.floor(-a/s));if(z<0)F.push([-z,-a,s]);else if(z===0){F.push([0,-a,s]);}if(z===b)return;a=z+s;}if(a<=b)F.push([a,b,s]);}
for(let x of [0,1])for(let y of [0,1]){
 let [a,b]=iv(0,1,x?0:-C[0],x?C[0]:0),[c,d]=iv(2,1,y?0:-C[1],y?C[1]:0),[e,f]=iv(0,2,-C[2],C[2]);
 if(a>b||c>d)continue;e=Math.max(e,a-d);f=Math.min(f,b-c);if(e>f)continue;
 if(x===y){reflect(2*e+p[0]-p[2],2*f+p[0]-p[2],2);continue;}
 for(let r of [0,1]){
  let A=e+((e^r)&1),B=f-((f^r)&1);if(A>B)continue;
  let clamp=z=>Math.min(B,Math.max(A,z));
  let k=a-c,K=b-d,t=clamp(k-((k^r)&1)),T=clamp(K-((K^r)&1)),z=clamp(t+2),Z=clamp(T+2);
  // compute nearest parity points before clamping, not after
  z=clamp(k-((k^r)&1)+2);Z=clamp(K-((K^r)&1)+2);
  let min=Math.min(2*Math.max(a,c+t)-t,2*Math.max(a,c+z)-z),max=Math.max(2*Math.min(b,d+T)-T,2*Math.min(b,d+Z)-Z);
  let shift=p[0]+p[2]-2*p[1];reflect(2*min+shift,2*max+shift,4);
 }
}return F;}
function brute(L,H,D){let z=new Set();for(let a=L[0];a<=H[0];a+=2)for(let b=L[1];b<=H[1];b+=2)for(let c=L[2];c<=H[2];c+=2)if(Math.abs(a-b)<=D[0]&&Math.abs(b-c)<=D[1]&&Math.abs(a-c)<=D[2])z.add(Math.abs(Math.abs(a-b)-Math.abs(b-c)));return [...z].sort((a,b)=>a-b);}
let q=81223;function ran(n){q=(Math.imul(q,1664525)+1013904223)>>>0;return (q>>>8)%n;}
let holes=0,first=null,max=0;
for(let i=0;i<50000;i++){let L=[ran(13),ran(13),ran(13)],H=L.map(x=>x+2*ran(7)),D=[ran(18),ran(18),ran(18)],P=exact(L,H,D),A=new Set();for(let [a,b,s] of P)for(let u=a;u<=b;u+=s)A.add(u);let a=[...A].sort((a,b)=>a-b),b=brute(L,H,D);if(a.join()!==b.join())throw Error(JSON.stringify({L,H,D,P,a,b}));max=Math.max(max,P.length);if(a.some((v,j)=>j&&v-a[j-1]>2)){holes++;first??={L,H,D,a,P};}}
return {tests:50000,holes,first,max,witness:exact([1,3,2],[5,7,6],[4,5,5])};
})());
```
