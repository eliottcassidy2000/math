# Repairing the periodic prime-wheel trap without cooling it

[Shannon's residue-pricing calculation](https://github.com/eliottcassidy2000/math/commit/5cc14bc722cff30b5370abb4b09c12f0d94022ce) leaves the nonlinear fold unconstrained. There is a smaller repair alphabet that locks the fold obstruction in **every** row and still attains the unconstrained optimal edit rate at a larger cap. Here we use the physical half-gap convention, not the normalized half-gap-minus-one convention.

Keep each pair (6,6) and permit only \(z\equiv3\pmod6\) at the final position of each (6,6,3) block. Then every value of every difference row remains a multiple of 3, and division by 3 followed by reduction modulo 2 gives the same XOR tape as the unedited motive. The starting period-three state is (0,0,1). Its first difference is (0,1,1), and it thereafter rotates through the three nonzero even-parity states. Thus from depth one, **exactly two in every three columns are at least 3**. This is not just persistence of some unspecified bad cell. Choose an inspection column in the rotating phase if a particular finite depth is the target. The four-vertex tournament/K4 perspective is the parent-to-child XOR rule with the marked mod-3 lattice retained: the bit controls a lower bound only because the three-divisibility is carried along.

## Sharp edit price under this fold-preserving alphabet

For wheel 105 the starts are the 16 values satisfying the three unit tests at offsets 0, 6, 12. The same seam walk as Shannon's permits an edge \(x\mapsto x+12+z\pmod {105}\) only when both ends are starts and \(z\equiv3\pmod6\). The complete price frontier is:

| Cap on half-gaps | Minimum edit rate | One cyclic list of last gaps, starting at 11 |
|---:|---:|:---|
| Below 27 | No indefinite compatible cycle | |
| 27–62 | 2/5 | 3,3,9,27,3 |
| 63–68 | 1/3 | 3,3,63 |
| 69 and above | 1/4 | 3,3,69,3,3,3,27,3 |

For a conceptual check on the first optimal cap, the unedited run bound is four. In a run-head reset, one needs \(z-3\equiv3\pmod7\) and \(z-3\equiv0\pmod6\). Below 69 only z=27 qualifies, shifting the mod-5 phase 2→1, and therefore cannot cycle. The next candidate, 69, shifts it 1→2. The two resets alternate. Below 27 one can still reset some shorter runs, but the explicit seam graph has no cycle. The following min-plus replay certifies every intermediate breakpoint (and a rate below 1/4 is impossible by the run bound).

```js
const P=[3,5,7], Q=105;
const V=Array.from({length:Q},(_,i)=>i)
 .filter(x=>[0,6,12].every(a=>P.every(p=>(x+a)%p)));
function price(B){
 let best=Infinity;
 for(let s of V){
  let a=new Map([[s,0]]);
  for(let t=1;t<=V.length;t++){
   let next=new Map();
   for(let [x,c] of a)for(let z=3;z<=B;z+=6){
    let y=(x+12+z)%Q;
    if(V.includes(y))next.set(y,Math.min(next.get(y)??Infinity,c+(z!==3)));
   }
   a=next;
   best=Math.min(best,(a.get(s)??Infinity)/t);
  }
 }
 return best;
}
for(let B=6;B<=69;B++){
 const target=B<27?Infinity:B<63?2/5:B<69?1/3:1/4;
 if(price(B)!==target)throw Error(B);
}
```

For *any one fixed odd squarefree wheel* with a nonempty set of legal block starts, coarse repair preserving the fold is always possible at some finite cap. Include 3 in the wheel if desired and hold its initial nonzero class fixed. To reset a block start to itself solve \(z\equiv-12\pmod Q\), \(z\equiv3\pmod6\); these are compatible even at the shared factor 3. Pick the positive representative at most \(\operatorname{lcm}(Q,6)\). If the wheel includes primes for which the three offsets independently leave no start, this construction does not apply (for this motif, no odd prime causes that). The positive representative cannot be the original 3 unless Q divides 15; edits need not be minimal for the general wheel.

No single periodic tape passes all prime tests; each finite-wheel construction is a different tape, not a prime tuple theorem. What is proved is that even keeping a marked residue ladder and preserving a native nonbinary fold does not force cooling under any *fixed* odd wheel. The arithmetic target shifts to controls that grow with the cone.
