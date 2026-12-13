# The conflict graph of a Gilbreath chronology

Start from [marked swap balls](https://github.com/eliottcassidy2000/math/blob/eb9d074e462f4b659af8f0f2f19698df0628f854/research/hadamard_gilbreath_chronology_balls_20261213.md), [Shannon's exchange identity](https://github.com/eliottcassidy2000/math/commit/e320b79e4bb49b6ab97c0fbc85934ae5eb0229e7), and the [forward/backward height-shelf gluing rule](https://github.com/eliottcassidy2000/abstract-structures/commit/4b014d5aeaa8f79752342a90517592d74075bd30).

Label each driver occurrence. For amplitudes a,b define m(a,b)=min(a,b,|a−b|). The **conflict graph** has an edge exactly when m(a,b)≥2. Record only the observed relative order on these edges. All labeled schedules with that same record are the linear extensions of its acyclic orientation. Their terminal heights form one parity shelf, even if we impose an arbitrary nonnegative weighted adjacent-swap budget from a marked schedule in that class. Pair weights may depend on the labels, but not on incoming height. Unit/hot chronology is one instance; adjacent hot amplitudes are also permitted to change order.

More generally let P be any precedence poset and M the maximum m(a,b) of an incomparable pair (zero if none). Inside any weighted budget ball centered at an extension of P, successive distinct attained heights have distance at most 2M. If M=0 the endpoint is constant. If M≤1, the attained set is the whole parity shelf from its minimum to its maximum. These bounds are uniformly sharp.

## Proof

Between two extensions, bubble each desired next label left until they agree. Every passed pair is reversed relative to the target and so is incomparable. Each reversed pair swaps exactly once, proving that the least weighted cost is the sum of weights of differently ordered pairs. In particular every budget ball is connected by a sorting path toward its center that never increases cost.

The actual difference of swapping a≤b at incoming height x is, before the common suffix, 2 min(x,a,b−a,max(0,b−x)), by the exchange identity. The common suffix is nonexpansive. Therefore an edge of the budget-ball graph alters the observed height by at most 2M. It does not alter parity, irrespective of the order, since the final parity is the initial parity plus the sum of amplitudes modulo two. A path from a minimizer to a maximizer must cross each gap in its image by some single edge, which proves the bound. Apply this with the orientation's transitive closure: every conflict edge is now comparable, so M≤1. Conversely, any acyclic orientation of the conflict graph has a topological ordering, hence defines a nonempty class. This is a selective replacement for fixing the total order of every hot driver.

For sharpness, any a≥2,b≥a+2 gives the two schedules [a,b] and [b,a] from x=a; their sole output gap equals 2m(a,b). In fact the same two-letter argument works for any m>0. Thus arbitrarily permutable alphabets enjoy the no-holes theorem uniformly over words, starts and budgets **iff** the amplitudes ≥2, ignoring repetitions, are contained in one consecutive pair. Neither an overall gcd of one nor bounding hot-letter counts suffices. On a given actual tape more swaps may be harmless at their entering heights; the conflict graph is the exact uniform two-letter criterion, not an assertion about necessity for a particular suffix.

The chronological graph describes hypothetical comparisons and leaves the true order marked. The remaining arithmetic problem is still to control that particular order, not find some permutation that cools it. For the shared [1,4,1,1] example from height one, the checked one-swap shelf is {0,2}; the two-swap shelf is {0,2,4}.

## Replay (45,733 exact checks)

```js
const fold=(w,x)=>w.reduce((q,c)=>Math.abs(q-c),x);
const cost=(a,b)=>Math.min(a,b,Math.abs(a-b));
function* perm(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const t of perm(a.filter((_,j)=>j!==i)))yield [a[i],...t]}
const P=[...perm([0,1,2,3])];
let checks=0;
for(let v=0;v<625;v++){
 const a=Array.from({length:4},(_,i)=>Math.floor(v/5**i)%5);
 const cls=new Map;
 for(const p of P){
  const pos=p.map((_,i)=>p.indexOf(i)); let sig="";
  for(let j=1;j<4;j++)for(let i=0;i<j;i++) if(cost(a[i],a[j])>1)sig+=Number(pos[i]>pos[j]);
  if(!cls.has(sig))cls.set(sig,[]);cls.get(sig).push(p);
 }
 for(const group of cls.values()){
  function dist(p,q){return p.reduce((s,i,j)=>s+p.slice(j+1).filter(k=>q.indexOf(i)>q.indexOf(k)).length,0)}
  let p=group[0];
  for(let d=0;d<=6;d++)for(let x=0;x<=5;x++){
   const r=[...new Set(group.filter(q=>dist(p,q)<=d).map(q=>fold(q.map(i=>a[i]),x)))].sort((m,n)=>m-n);
   if(r.some((y,i)=>i&&y!==r[i-1]+2))throw Error([a,p,d,x,r]);checks++;
  }
 }
}
for(let a=2;a<=20;a++)for(let b=a+2;b<=25;b++){
 const x=a, v=fold([a,b],x),u=fold([b,a],x);
 if(v-u!==2*cost(a,b)||v-u<4)throw Error([x,a,b,u,v]);checks++;
}
const w=[1,4,1,1];if(fold(w,1)!==2||fold([4,1,1,1],1)!==0||fold([1,1,4,1],1)!==2)throw Error("marked witness");
console.log({checks});
```
