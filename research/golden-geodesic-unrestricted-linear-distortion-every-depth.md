# Exact unrestricted linear distortion at every Petersen register depth

For the [iterated alternating-port rings inspired by Gurwell](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md), the pointwise minimum for lifting a named nonzero Petersen word x to depth r is 3^r|x|. The optimal worst-case multiplicative stretch among **all linear sections** to depth r is exactly **4/3 for every r≥1**. At the first scale this strengthens the earlier locally linear claim; the upper bound at later scales uses a two-stage address rule, not a repeated 4/3 loss.

## Unrestricted lower bound from an untouched pentagon

At any old vertex, the ring bit of a linear section is a linear functional on the full Petersen cycle space. If it does not factor through the local bridge pattern, it is nonzero on the subspace of words with all three incident bridges zero. That subspace is the cycle space of Petersen minus the vertex. It is four-dimensional and spanned by pentagons avoiding the vertex. A check at one vertex suffices by vertex transitivity: label by the lexicographic two-subsets of {0,1,2,3,4}, list edges lexicographically by endpoints, and at the first vertex a basis is the four edge masks 4336, 5672, 8600, 19136. Each has weight five and avoids the vertex; exact rank four is checked below.

Thus some untouched pentagon triggers an entire six-edge ring if the section is nonlocal. Its total lifted weight is at least 15+6=21, for stretch 7/5>4/3. If every ring bit factors locally, the [earlier exhaustive first-level minimax](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md) gives lower bound 4/3. Projecting any deeper linear section to the first level gives a first-level linear section. The recursive pointwise minimum for subsequent lift multiplies that projected weight by at least 3^(r−1), so the same lower bound holds at depth r.

## A single hot port per original vertex gives the matching upper bound

Write the local selected bridge pattern at a degree-three vertex as (x_1,x_2,x_3) with even sum. The two-edge arc opposite port j has common bit x_j+m. A nonzero locally linear rule sets m=x_j for one j. It charges the active pattern with the j-th bridge absent. At port j the new three local bridge bits are an invertible permutation of the old two-dimensional pattern; at each other port one bit is identically zero, and the image is at most one-dimensional. Every spacer also has local image at most one-dimensional. On a rank-one or rank-zero restricted image a shortest arc rule can be chosen linearly and introduces no new rank-two image. Hence the recursive image has exactly one chain of hot rank-two ports per original vertex, with every other port admitting the pointwise shortest linear choice. No geometry outside that chain needs the nonlinear decision.

Mark at the first stage, in the same vertex and incident-edge order as the replay,

    h0 = (0,0,1,0,2,2,0,1,1,0).

On each hot chain use the preimage of the following fixed original mark from stage two onward:

    h1 = (1,2,0,1,0,1,2,2,0,1).

The rank-two hot map is invertible, so these charge instructions always select a legal linear rule. Let C0,C1 count the original vertices at which x hits the respective mark. Direct replay on the 63 nonzero original words gives **2C0+C1≤|x|**. For this h0, h1 is the unique choice with this inequality (among the 59,049 locally marked possibilities). Therefore the depth-r weight is

    3^r|x| + 2·3^(r−1) C0 + (3^(r−1)−1) C1
    ≤ 3^r|x| + 3^(r−1)|x|.

Equality occurs for words with 2C0=|x| and C1=0, in particular the marked critical eight-edge words. The fixed second-stage marks prevent the first-stage worst case from compounding.

This is a statement about the iterated **coarse** graph register; it does not identify those hot ports with the fine projective write paths in the preprint. The structural lesson is that local linearity at successive scales need not multiply the linearization loss: preserve where the rank-two information actually lives, and send the cheaper mark down that chain.

## Archive links

- [Two-grid geodesic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/eb28defbcb43ce7a6b6a7ebe8771396d3154d227/abstract-concepts/golden-geodesic-two-grid-curvature-fractal-seam.md): one persistent global coordinate differs from newly created local cycle freedoms.
- [Three-plus-one energy](https://github.com/eliottcassidy2000/math/blob/44f8697a22781c913dbb498bb60e61b85cdc88d4/research/geodesic-three-plus-one-fractal-balanced-charge-energy.md): separately optimal choices can fail to refine; here a second labeled policy solves the compatibility problem.
- [Ragged moving-leg barcode](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38457ee677e7b4b7535e3180ba3cd5cedcf4b4f4/research/project03-ragged-overlap-one-moving-leg-exact-price.md): keep the named chain on which the nontrivial comparison acts.

## Replay

```js
function pet(){
 const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
 const E=[],I=V.map(()=>[]);for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
 const B=[];
 for(let x=1;x<1<<15;x++){
   const t=I.map(J=>J.reduce((m,j,i)=>m|((x>>j&1)<<i),0));
   if(t.some(v=>v===1||v===2||v===4||v===7))continue;
   let z=x,n=0;while(z){z&=z-1;n++}B.push({x,n,t:t.map(v=>v?Math.log2(7^v):-1)});
 }
 let best=[Infinity,Infinity,Infinity], counts=[0,0,0], exemples=[];
 let frontier=new Map;
 for(let d=0;d<3**10;d++){
  let z=d,h=Array.from({length:10},()=>{let j=z%3;z=(z-j)/3;return j});
  let a=0,b=0,c=0;
  for(const {n,t} of B){let C=0;for(let j=0;j<10;j++)if(t[j]===h[j])C++;
   a=Math.max(a,C);b=Math.max(b,C*2520/n);if(n===5)c=Math.max(c,C);
  }
  const score=[a,b,c];for(let j=0;j<3;j++){if(score[j]<best[j]){best[j]=score[j];counts[j]=0;exemples[j]=h}if(score[j]===best[j])counts[j]++;}
  const key=score.join(',');frontier.set(key,(frontier.get(key)||0)+1);
 }
 return {B,E,I,best,counts,exemples,weightProfile:Object.fromEntries([...new Set(B.map(q=>q.n))].map(n=>[n,B.filter(q=>q.n===n).length])),extremals:[...frontier].filter(([k])=>k.split(',').some((a,j)=>+a===best[j]))};
}
const {B,E,I,best,exemples}=pet(),basis=[4336,5672,8600,19136],piv=[];
for(let x of basis){if(!B.some(v=>v.x===x&&v.n===5)||I[0].some(j=>x>>j&1))throw Error("basis support");
 let y=x;while(y){const j=31-Math.clz32(y);if(!piv[j]){piv[j]=y;break}y^=piv[j]}if(!y)throw Error("basis rank");}
if(best[1]!==1260)throw Error("first minimum");
const h0=exemples[0],h1=[1,2,0,1,0,1,2,2,0,1],C=(u,t)=>t.reduce((v,z,j)=>v+(z===u[j]),0);
const ok=h=>B.every(({n,t})=>2*C(h0,t)+C(h,t)<=n);
if(!ok(h1)||!B.some(({n,t})=>2*C(h0,t)===n&&C(h1,t)===0))throw Error("second marks");
let count=0;for(let i=0;i<3**10;i++){let z=i;const h=Array.from({length:10},()=>{let j=z%3;z=(z-j)/3;return j});if(ok(h))count++;}
if(count!==1)throw Error("uniqueness");
console.log({basis,h0,h1,count});
```
