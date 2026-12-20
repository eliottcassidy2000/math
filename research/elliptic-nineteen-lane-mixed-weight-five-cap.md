# At most four weight-five rows in a mixed 19-lane bank

[Euler's Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) shows that deletion does not produce a 19-lane bank. Combining [the forced 5/6 weights](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md) with [Hadamard's canonical residual board](https://github.com/eliottcassidy2000/math/blob/aac8360a36f047a2c9ec2b39ae6d79800b183c9e/research/hadamard-elliptic-nineteen-lane-weight-six-canonical-residual.md), the mixed 19-lane case must have **one to four weight-five rows and five to eight weight-six rows**. The all-five branch is not addressed.

Pin a weight-six row. Its outside projection has dimension eight, with check columns the 13 points in an affine hyperplane. Relabel the four-bit affine coordinates so that the omitted points are 0,1,2; any three distinct binary affine points are equivalent. Outside words have even size and their point labels XOR to zero. There are 55 weight-four words, all affine planes.

The remaining eight named rows must project to an independent basis. A weight-five row meets the pinned row in exactly one site, hence projects to a plane. Two such planes meet at most once. A further weight-six row meets the pinned row in zero or two sites; its projection is a size-six zero-sum set or a plane, respectively. It meets each weight-five row in exactly one site, hence the size-six projection must meet its plane once and the plane projection at most once. Two weight-six projections meet at most twice; if at least one has size six, that row has no inside sites, so their intersection must also be even. These are necessary conditions only; they keep neither the six inside bits nor the full outside-distance tests.

The exhaustive join below first builds independent, pairwise at-most-once meeting packs of planes, then tries compatible independent extensions by the weight-six projections. Filtering by membership in the current span is safe because the span only grows. For k=5,6,7,8 there are respectively 11,160; 2,312; 0; 0 eligible first packs and **no** complete projected basis. Independently, omitting the rank filter on the first pack yields 392 seven-plane packs and 48 eight-plane packs; all have rank six.

```js

const keep=Array.from({length:16},(_,i)=>i).filter(x=>x>=3),fl=[],w6=[];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let x=0;x<8192;x++){let p=pc(x);if(p!==4&&p!==6)continue;let v=0,y=0;for(let i=0;i<13;i++)if(x>>i&1){v^=keep[i];y|=1<<keep[i]}if(!v)(p===4?fl:w6).push(y)}
function span(L){let a=new Set([0]);for(let t of L)for(let s of [...a])a.add(s^t);return a}
function add(S,x){return new Set([...S,...Array.from(S,y=>y^x)])}
function run(k){
let examined=0,full=0,example;
function complete(F,S){
 examined++;
 let C=[...fl.filter(t=>!S.has(t)&&F.every(f=>pc(t&f)<=1)),...w6.filter(t=>!S.has(t)&&F.every(f=>pc(t&f)===1))];
 function dfs(L,S,C){
  
  if(S.size===256){full++;example={F,L};return;}
  for(let i=0;i<C.length;i++){if(C.length-i<8-Math.log2(S.size))break;let x=C[i],Sz=add(S,x);dfs([...L,x],Sz,C.slice(i+1).filter(y=>!Sz.has(y)&&pc(x&y)<=2&&(pc(x)===4&&pc(y)===4||pc(x&y)%2===0)));}
 }
 dfs([],S,C);
}
function pack(F,S,c){
 
 if(F.length===k){complete(F,S);return;}
 for(let i=0;i<c.length;i++){if(F.length+c.length-i<k)break;let x=c[i],Sz=add(S,x);pack([...F,x],Sz,c.slice(i+1).filter(t=>pc(t&x)<=1&&!Sz.has(t)));}
}
pack([],new Set([0]),fl);return {k,examined,full,example}
}

console.log([5,6,7,8].map(run));
```

Use [Shannon's affine-plane erasure design](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md) in reverse: instead of assigning line rows in a complete plane, test whether a punctured geometry has enough independently compatible planes. The [Schläfli reference matching cap](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) similarly keeps intersections named; the [six-site Paley cut](https://github.com/eliottcassidy2000/math/blob/867fee9a104cb66af96ab89071ff350c37093b92/research/gauss-projective-paley-mixed-correlations-anchor-zeta.md) also adds genuine information beyond plane-only reads. This is a finite erasure filter, not a rational rank computation.
