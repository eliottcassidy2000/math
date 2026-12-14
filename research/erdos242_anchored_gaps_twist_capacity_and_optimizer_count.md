# Erdős–Straus anchored divisor graphs: exact gap formula, including the twist

[Anchored path recurrence](https://github.com/eliottcassidy2000/math/commit/1e8fc2e65f5676530df816e40502ad5edbe82f5e) · [Parallel sheet-preserving interval formula](https://github.com/eliottcassidy2000/math/commit/dff5a4f00508d14cfa5f51a43b2038cb7d483d2f) · [Atlas: cross-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md).

For an Erdős–Straus row, the exact anchored independent-set capacity on a complement-fixed divisor coset can be read from the cyclic gaps between anchors. The formula handles both sheet-exchanging reflections and twisted cosets, and counts the maximizing sets. This replaces the path recurrence when the only positional constraints are required anchors; certified forbidden vertices still call for the more general recurrence.

## Gap theorem

Use t indices on a cyclic two-sheet component. Independent sets choose at most one label 0/1 per index. In an untwisted component, occupied adjacent indices must have equal labels. In a twisted component, use lifted integer indices and the same rule, but a label at i+t is the opposite of its label at i. The twist comes from the strides t and t+1 on Z/(2t): internal adjacent indices have a forbidden cross-label edge, reversed when closing the circle. Complementation is a reflection of indices, with the sheet action on the lift and the deck rule on reducing indices.

Fix a nonempty complement-invariant set of required anchors with no internal edge. Between consecutive anchors on the lifted circle, record the gap length d in index steps and whether the endpoint labels differ, using the lifted label at the closing endpoint. Call a differing gap a transition. The reflection permutes gaps and preserves transition status. Let T count transition gaps, and let F count those transitions whose gap is fixed by the reflection and whose d is odd. Then
```
capacity = t−T−F;
number of maximizing extensions = product(d−1 over two-gap reflection orbits of transitions).
```
In the product use one gap from each indicated orbit.

**Proof.** In a nontransition gap fill every interior index with the common endpoint label. A transition needs at least one blank. If the gap and its reflected mate are distinct, choose any one blank in the first gap and reflect its position; labels on either side of the blank are then forced by adjacency. This gives d−1 choices for that orbit. A reflection-fixed transition exchanges its endpoints and flips the local labels, since the endpoint labels are opposite. At even d the single blank must be the midpoint. At odd d, the blank set must contain two reflected positions; if they are not the central consecutive pair, an occupied middle run is fixed as a run by reflection while its label is flipped, which is impossible. The central pair works and is the unique maximizing choice. All gap fillings meet only at prescribed anchors. This proves both statements. All admissible transition gaps have d≥2, so the required blanks fit. If the anchors themselves contain an edge there is no extension at any size.

The formula costs only one scan over already sorted anchors; it does not scan all t positions just to compute capacity. For a sheet-preserving untwisted reflection no fixed transition gap can occur, and T is twice the number of alternating anchor runs of either color when both colors occur, matching the separate interval formula.

## A row needing the odd-axis penalties

At p=367, take x=108, residual m=65. In the identity coset, p has order 12 modulo 65, −1 lies on the other sheet, and complement uses reflection i↦5−i while exchanging sheets. The first three divisors and their complements put residues {1,3,36,43} in this coset, giving lifted anchors (0,0), (5,1), (7,0), (10,1). Consecutive gaps have lengths 5,2,3,2, all transitions. The length-5 and length-3 gaps are reflection-fixed, so T=4 and F=2. The true capacity is 6, not the 8 obtained by charging one per transition. The divisor cloud occupies 8 residues in this coset, so it forces an edge. The length-two paired gaps have only one maximizing blank choice. The edge 4↦27 under multiplication by −p gives the certified row
```
4/367 = 1/108 + 1/621 + 1/33764.
```
This is a row certificate, not a new-prime count or an all-prime proof of Erdős #242.

## Exact finite replay

Exhaustively compare both formulas to all independent anchor completions through nine indices: 3,978 nonempty invariant anchor patterns, including 906 with a fixed odd transition.
```js
const mod=(a,n)=>((a%n)+n)%n;
function setup(t,tw,k,eps){
 const b=(i,c)=>mod(c^(tw*(Math.floor(i/t)&1)),2);
 const f=(i,c)=>mod(i,t)+t*b(i,c);
 const tau=Array.from({length:2*t},(_,u)=>f(k-u%t,+(u>=t)^eps));
 const g=Array.from({length:2*t},(_,u)=>[-1,0,1].reduce((a,j)=>a|(1<<f(u%t+j,1-(u>=t))),0));
 return {tau,g};
}
function gaps(t,tw,k,A){
 let T=0,F=0,W=1;
 for(let i=0;i<A.length;i++){
  const [u,c]=A[i],v=A[(i+1)%A.length][0]+(i===A.length-1?t:0);
  const d=A[(i+1)%A.length][1]^(i===A.length-1?tw:0);
  if(c!==d){T++;if(mod(k-u-v,t)===0){if((v-u)%2)F++;}else if(u<mod(k-v,t)) W*=v-u-1;}
 }
 return [t-T-F,T,F,W];
}
let tests=0,oddFixed=0;
for(let t=1;t<=9;t++)for(let tw=0;tw<2;tw++)for(let k=0;k<t;k++)for(let eps=0;eps<2;eps++){
 const {tau,g}=setup(t,tw,k,eps), vals=new Map();
 function scan(i,mask,ct){
  if(i===t){
   for(let j=0;j<2*t;j++)if((mask>>j)&1)if(!((mask>>tau[j])&1))return;
   for(let sub=mask;sub;sub=(sub-1)&mask){
    let good=true;for(let j=0;j<2*t;j++)if(((sub>>j)&1)&&!((sub>>tau[j])&1)){good=false;break;}
    if(good){const [old,mul]=vals.get(sub)??[-1,0];if(ct>=old)vals.set(sub,[ct,ct===old?mul+1:1]);}
   }return;
  }
  scan(i+1,mask,ct);
  for(let u=i;u<2*t;u+=t)if(!(g[u]&(mask|(1<<u))))scan(i+1,mask|(1<<u),ct+1);
 }
 scan(0,0,0);
 for(const [mask,[max,mul]] of vals){
   const A=[];for(let i=0;i<t;i++)for(let c=0;c<2;c++)if(mask>>(i+c*t)&1)A.push([i,c]);
   const [v,T,F,W]=gaps(t,tw,k,A);
   if(v!==max||W!==mul)throw Error(JSON.stringify({t,tw,k,eps,A,v,max}));
   tests++;if(F)oddFixed++;
 }
}
console.log(tests,oddFixed);
```
