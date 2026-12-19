# Equal 2→6 wheel counts, different cost: the side bit and the S₆ comparison

## Exact prime-wheel example and control

Use the mod-6 wheel, keeping actual numbers coprime to 6 between the prime endpoints. The *holes* are admissible wheel positions that are not prime. Use the archive's integer apex: take half of the consecutive-prime gaps, then repeatedly take neighboring absolute differences. The relevant marked old block is A=(0,2,12,14,18,20,24), up to translation. It has apex 3. The [pinned prime-block source and its exact primality checks](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_wheel_fronts.py) include both continuations below; the new comparison aligns them by wheel misses rather than by extension length.

| First actual prime | Added offset relative to old A | All prime offsets relative to first prime | Old holes → full holes (same origin as prime offsets) | Other child apex | New apex |
|---|---:|---|---|---:|---:|
| 18,540,463 | −16 (left) | 0,16,18,28,30,34,36,40 | {22,24} → {4,6,10,12,22,24} | 0 | 3 |
| 5,436,269 | +38 (right) | 0,2,12,14,18,20,24,38 | {6,8} → {6,8,26,30,32,36} | 1 | 2 |

These intervals contain no skipped primes; the replay uses trial division for every integer in them. Both blocks present the same input shape A, old apex 3, and hole count transition 2→6. Those data do **not** determine what the extension costs. The missing bit has a simple exact form in this model: **which side was extended?** Because the old offsets occupy both allowed classes modulo 3, its first prime must be 5 mod 6. To add exactly four holes with one new endpoint, that endpoint must be the fifth admissible wheel position outward from the chosen old endpoint. The left positions are −4,−6,−10,−12,−16 and the right positions are 26,30,32,36,38. Thus there is only one possible offset on each side, both occur on consecutive primes, and the apex is 3 on one side and 2 on the other. This proves one bit is necessary and sufficient **given A, a single new endpoint, and the 2→6 hole counts**. It is not a universal Gilbreath rule.

## What the symmetric-group tower actually does

For n≥3, n≠6 the canonical inner map identifies S_n with Aut(S_n); the trivial S₁ is fixed too. For S₂ the inner map kills all of C₂ and the automorphism group is trivial. For S₆ the inner map is an embedding of index two into A=Aut(S₆), of order 1,440. The next canonical step is an isomorphism. For the last assertion, [Wilson's count |Aut(A₆)|=1440](https://cjhb.site/Files.php/Books/Book%20Series/GTM/251%20The%20Finite%20Simple%20Groups%20by%20Professor%20Robert%20A.%20Wilson.pdf#page=34) identifies A with Aut(A₆) by restriction. Indeed A₆ is characteristic in S₆, and an automorphism of S₆ acting trivially on A₆ is trivial because C_(S₆)(A₆)=1. Inside A, the embedded A₆ is the derived subgroup: A/A₆ is abelian (S₆/A₆ is central of order two and the residual quotient is cyclic) and [S₆,S₆]=A₆. C_A(A₆)=1 by the same restriction argument under conjugation. Hence Aut(A) injects by restriction into Aut(A₆), of size |A|, while Inn(A) already has size |A|. In particular **S₆ does not collapse to S₂**. The order-two object here is the outer *quotient*.

## The natural two-rail marked experiment has exactly three quotient sizes

Artificially label the six holes by six abstract labels and remember the two old holes as an unordered pair. Arbitrary relabeling is a deliberately imposed symmetry of this marked model, **not** a symmetry asserted for the positions of primes. The usual S₆ has 15 such pair states. Its outer twist is the action on the 15 perfect matchings of the six labels. One can see this using the six 1-factorizations of K₆: any two share one perfect matching, and each perfect matching lies in two 1-factorizations. The action on 1-factorizations is faithful; a transposition acts as three swaps rather than one. The replay below checks all these finite claims directly. Equivalently see [Wilson's two six-point actions](https://webspace.maths.qmul.ac.uk/r.a.wilson/MAS428-2007/notes2.pdf).

**Exact result.** In the natural lifted 30-state action of A=Aut(S₆), the only surjective equivariant quotient sizes are **1, 2, 30**. In particular no 15-state quotient retains all the ordinary pair marks under the outer symmetry.

Construction: identify H=Inn(S₆) with S₆, take its pair set X, and form the induced A-set A×_H X (identify (ah,x) with (a,hx)). This gives an ordinary pair orbit and an outer-twisted matching orbit for H, interchanged by A\H. An ordinary transposition fixes seven pairs (itself and the six pairs on its four fixed labels) but only three matchings (its own edge must be present). This proves the two H-sets are not isomorphic. Both are primitive H-sets: on pairs, any identification of two distinct pairs forces identification along either the graph of intersecting pairs or the graph of disjoint pairs, and both graphs are connected. The matching case follows by twisting. If an A-equivariant quotient identifies two marks in one orbit, primitivity collapses that entire orbit, and then the other too. It has one or two states. If neither orbit is collapsed, the two images either are disjoint or coincide as H-orbits. The latter would give an H-equivariant bijection between pairs and matchings, contradicted by the fixed counts. Thus there are 30 states in this case. The 2-state quotient exists by retaining just the pair-versus-matching type.

**Comparison boundary.** The wheel needs a left-versus-right bit to recover an apex in this exact chart. The group needs a pair-versus-matching bit to distinguish the two marked rails, and its outer action swaps them bijectively. These are different bits. The 30→2 group quotient drops addresses; it is not an automorphism, just as projecting the wheel to counts is not a reversible step. This supplies a precise analogy and an explicit reason it is not an equivalence of the prime process, the S₆ tower, or Collatz.

## Standalone replay (JavaScript)

```js
const req=(b,x)=>{if(!b)throw Error(JSON.stringify(x))};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const apex=a=>{let d=a.slice(1).map((x,i)=>(x-a[i])/2);while(d.length>1)d=d.slice(1).map((x,i)=>Math.abs(x-d[i]));return d[0]};
const holes=(p,a)=>Array.from({length:a.at(-1)-a[0]+1},(_,i)=>a[0]+i).filter(i=>(p+i)%2&&(p+i)%3&&!a.includes(i));
const old=[0,2,12,14,18,20,24];
for(let [p,x,cut,H0,H1,vals] of [
 [18540463,[0,16,18,28,30,34,36,40],1,[22,24],[4,6,10,12,22,24],[0,3,3]],
 [5436269,[...old,38],0,[6,8],[6,8,26,30,32,36],[3,1,2]]
]){
 let u=cut?x.slice(1):x.slice(0,-1);
 req(eq(u.map(a=>a-u[0]),old),u);
 req(eq(x,Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>prime(p+i))),p);
 req(eq(H0,holes(p,u))&&eq(H1,holes(p,x)),p);
 req(eq(vals,[apex(x.slice(0,-1)),apex(x.slice(1)),apex(x)]),p);
}
const U=[0,1,2,3,4,5], name=(a,b)=>a<b?''+a+b:''+b+a;
function matches(u){if(!u.length)return [[]];return u.slice(1).flatMap(v=>matches(u.filter(x=>x!==u[0]&&x!==v)).map(m=>[name(u[0],v),...m].sort()))}
const M=matches(U),P=[];
function pent(s,j,used){if(s.length===5){P.push(s);return}for(let i=j;i<M.length;i++)if(M[i].every(e=>!used.includes(e)))pent([...s,i],i+1,[...used,...M[i]])}
pent([],0,[]);
req(M.length===15&&P.length===6,[M.length,P.length]);
for(let i=0;i<M.length;i++)req(P.filter(p=>p.includes(i)).length===2,i);
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)req(P[i].filter(m=>P[j].includes(m)).length===1,[i,j]);
function perm(u){return u.length?u.flatMap(v=>perm(u.filter(w=>w!==v)).map(q=>[v,...q])):[[]]}
function acts(g){const m=M.map(x=>M.findIndex(y=>eq(y,x.map(e=>name(...e.split('').map(i=>g[+i]))).sort())));return P.map(x=>P.findIndex(y=>eq(y,x.map(i=>m[i]).sort((a,b)=>a-b))))}
const actions=perm(U).map(acts);req(actions.every(x=>x.every(i=>i>=0))&&new Set(actions.map(x=>x.join())).size===720,'faithfulness');
const T=acts([1,0,2,3,4,5]);req(T.every((t,i)=>t!==i&&T[t]===i),T);
console.log('Two actual prime controls; 15 matchings, six 1-factorizations, faithful actions and outer swap verified.');
```
