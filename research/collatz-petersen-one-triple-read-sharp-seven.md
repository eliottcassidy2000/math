# One known triple read improves the Petersen class test

In the [Petersen eight-read class model](https://github.com/eliottcassidy2000/abstract-structures/blob/2628fc834b3807f3c9c09bfedfa585147532cab8/abstract-concepts/three-to-five-moore-pentagon-edge-read-fault-budget.md), one hidden vertex is either on the outer pentagon (A) or inner pentagon (B). A physical read is the indicator that the hidden vertex lies in its named support. At most one report may be wrong and no position may be read twice. Petersen is presented as outer cycle step 1, inner cycle step 2, and the matching spokes. This note replaces exactly **one** of those fifteen edge supports with the union of its endpoints and any third vertex; the other fourteen supports stay available.

**Every choice of replacement has exact adaptive cost seven.** For fixed reads, seven suffice iff the replacement adds a third point of the same pentagon which is adjacent along that pentagon to one of the original endpoints. In every other case, including all replacements of spokes, fixed cost stays eight.

For example use outer labels 0–4 cyclically and inner labels 5–9 in step-two order. Replace outer support {0,1} by {0,1,2}. A seven-read fixed bank is:
```
{0,1,2}, {3,4}, {5,7}, {6,8}, {7,9}, {5,8}, {6,9}.
```
The two outer supports partition their class, so every outer word has weight one. Every inner vertex has at least two reads among the disjoint inner coordinates. Thus every cross-class pair has distance at least three. The extra vertex is useful precisely because it is a whole extra witness, not a second reading of one old bit.

## Exhaustive certificate

Rotation on the pentagon coordinates and automorphisms interchanging the two pentagons reduce the substituted edge to outer {0,1} or spoke {0,5}. Indeed, shifting the subscripts on both layers preserves the graph, and the swap of layers with simultaneous subscript multiplication by 2 interchanges the step-one and step-two edge families. Test every third vertex outside the chosen edge (eight in each case). Fixed banks are certified by cross-class Hamming distance at least three. Adaptive search keeps two masks of candidates that have used zero and one lie and a mask of remaining physical queries. Branch on the two reports and update only the exact lie counts. Stop as soon as all remaining candidates agree on class. Constant bits can be dropped because their truthful branch gives no information. The pair-distance prune is safe: if two opposing candidates can suffer a total of b further lies, up to b disagreements can always be answered compatibly with both, and equal queries never separate them.

The result answers the question behind [the third-strip exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) at the incidence-bank level. It does **not** realize the remaining fourteen reads in an actual square, does not authorize identifying two missing edges with the very same triple cell, and does not deal with a common fault on several reads. In particular the published 30-wrap template has multiple contaminated edges, so it cannot simply be fed into this one-substitution theorem. Archive connection: [geometric face gluing](https://github.com/eliottcassidy2000/math/blob/f4f1133ff859e5e3057b8a4169b17e9a953f49cc/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) tracks the incidence geometry; [shared-edge faults](https://github.com/eliottcassidy2000/abstract-structures/blob/d17d00df2eac46641ef5d94ed727c97aaeefb64d/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md) explain why changing the physical fault layer requires a different decoder.

```js
const bit=i=>1<<i;
const cyc=(s,d)=>Array.from({length:5},(_,i)=>bit(s+i)|bit(s+(i+d)%5));
const E=[...cyc(0,1),...cyc(5,2),...Array.from({length:5},(_,i)=>bit(i)|bit(5+i))];
const A=31,B=992,U=A|B, jobs=[];
for(let i=0;i<5;i++)for(let j=5;j<10;j++)jobs.push(bit(i)|bit(j));
function fixed(Q){let best=Infinity,count=0;for(let s=0;s<1<<Q.length;s++){
 const n=pop(s);if(n>best)continue;
 if(jobs.every(v=>{let d=0;for(let j=0;j<Q.length;j++)if((s>>j&1)&&pop(v&Q[j])===1)d++;return d>=3;})){if(n<best){best=n;count=0;}count++;}
 }return [best,count];}
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function adaptive(Q,ceiling){
 const memo=new Map();
 function go(x,y,s,k){
  const z=x|y;if(!(z&A)||!(z&B))return true;if(!k)return false;
  // Every remaining exact candidate of opposite class needs separation from each other.
  for(let i=0;i<10;i++)if(z>>i&1)for(let j=i<5?5:10;j<10;j++)if(z>>j&1){
    let c=0;
    // distance must exceed the sum of their remaining lie allowances
    const r=(x>>i&1)+(x>>j&1)+1;
    if(r>k)return false;
    for(let h=0;h<Q.length;h++)if((s>>h&1)&&pop(Q[h]&(bit(i)|bit(j)))===1)c++;
    if(c<r)return false;
  }
  const key=[x,y,s,k].join(":");if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(s>>i&1){
   const m=Q[i],c=U^m,t=s^bit(i);if(!(m&z)||!(c&z))continue;
   if(go(x&m,(y&m)|(x&c),t,k-1)&&go(x&c,(y&c)|(x&m),t,k-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 for(let k=3;k<=ceiling;k++)if(go(U,0,(1<<Q.length)-1,k))return k;
 return null;
}
function analyze(){
 const bins={};
 for(const i of [0,10])for(let u=0;u<10;u++)if(!(E[i]&bit(u))){
  const Q=E.slice();Q[i]|=bit(u);
  const f=fixed(Q),a=adaptive(Q,Math.min(8,f[0]));
  bins[i+":"+u]=[f,a];
 }return bins;
}
const ans=analyze();
for(const [key,[[n],a]] of Object.entries(ans)){
 const target=(key==="0:2"||key==="0:4")?7:8;
 if(n!==target||a!==7)throw Error(JSON.stringify([key,n,a]));
}
if(Object.keys(ans).length!==16)throw Error("orbits");
console.log(ans);
```
