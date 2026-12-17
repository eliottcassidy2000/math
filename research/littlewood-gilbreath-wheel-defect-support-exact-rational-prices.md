# Exact rational support prices for the growing alternating parity wheel

The [zero-defect slope](https://github.com/eliottcassidy2000/math/blob/d686a99094669466eafe37b95a6c6fb37913b52a/research/littlewood-gilbreath-growing-wheel-marked-poisson-clock.md) and the [first defect segment](https://github.com/eliottcassidy2000/math/blob/5738bdcd804371be4abc50d027cf5b540a5ba272/research/littlewood-gilbreath-alternating-wheel-first-defect-edge-marked-limit.md) do not describe the middle of the tradeoff. Here is an exact method for any rational penalty λ≥0. Optimize the score number of selected gaps minus λ times the number of alternating-half-gap mismatches. At each fixed wheel first take the long-run score per eligible site, then let the wheel grow.

**At λ=1 the resulting sharp support value is 229/340.** Thus retained density r and defect density δ per eligible site satisfy r−δ≤229/340+o(1), and the bound is asymptotically attained by some wheel subsequences. This is not the slope near zero defects and is distinct from the first, slope-two supporting line.

## A bounded memory construction

Scale the rewards by d, so an accepted letter earns d on a match and d−l on a wrong gap, with λ=l/d. Keep four dynamic programming scores indexed by last color p and next expected gap bit a. Skip preserves (p,a). Accept a candidate of color c moves to (c,a XOR 1) with the stated reward, according as p XOR c=a or not.

After each update, if one score in a fixed-a pair is below the other by more than l, raise it to exactly l below the larger. This does not change any future maximal score. A hypothetical path from the raised score either skips forever (and the larger score already wins), or takes a first future letter. On that acceptance both starting colors enter the identical state, and their costs differ by at most l. The raised score cannot beat a path from the larger state. Equivalently, for every fixed future word, clipping preserves the maximum over all continuations, so it can be applied at every step.

Subtract the global maximum. Each phase has a score within max(d,l) of that maximum: it can either keep the old global best if it is in that phase, or immediately take the next letter from the old best to enter that phase. The new global maximum has increased by at most d. Clipping puts both scores in each phase within another l. Thus normalized states are integral vectors in a fixed finite box, and iid fair colors give an exact finite Markov chain with a reward on each transition. Its mean long-run reward is rational, found from the recurrent classes and entry probabilities; eventual cycles in a class do not change the Cesàro reward.

## From the fair stream back to the wheel

For a fixed block, allow any starting state for free. Giving the same block an actual starting state instead reduces its optimum by at most 1+λ. If the expected bit already agrees, only the first newly selected gap can incur a different penalty. If it disagrees, omit the first selected letter of the free solution and then compare the first remaining gap; the lost reward is at most 1 and the new penalty at most λ. After that the states coincide. This permits block concatenation at a uniformly bounded loss per block, in either wheel or iid model.

Average over all starting residues mod the full wheel and compare long scans with H-block reset optima. The periodic long-run maximum exists by the finite state max-plus cycle description at fixed wheel (alternatively use the uniform block discrepancy and take arbitrarily large H). It is independent of starting position and phase since changing either costs only a bounded initial segment and initialization penalty. The difference between H times its rate per integer and the expected reset block optimum is between 0 and 1+λ in absolute value. For H=floor(L/ρ_y), fixed L, pass to the [marked Poisson local limit](https://github.com/eliottcassidy2000/math/blob/d686a99094669466eafe37b95a6c6fb37913b52a/research/littlewood-gilbreath-growing-wheel-marked-poisson-clock.md). The reset score is a functional of the ordered color tape bounded by its length, so the bounded second moment transfers expectations. Let L→∞. The Poisson letter count divided by L tends to 1; the fair-stream expected reward per letter converges to the finite-chain mean. This proves equality with the wheel support value.

## Exact certificate at λ=1

Enumerate normalized states in first-encounter order, starting from (0,0,0,0) and exploring input 0 before 1 in each row. There are 15 states, one transient all-zero state, and the other 14 form one communicating class. The stationary numerators over 340 are

```
0, 41, 41, 44, 25, 25, 44, 22, 18, 18, 22, 11, 9, 9, 11
```

The following verifies stationary balance and obtains reward 458/680 = 229/340 without floating-point arithmetic:

```js
const d=1,l=1,S=[],index=new Map();
function get(a){const k=a.join(',');if(!index.has(k)){index.set(k,S.length);S.push({a});}return index.get(k);}
get([0,0,0,0]);
for(let t=0;t<S.length;t++){
  const a=S[t].a;
  S[t].to=[0,1].map(c=>{
    const b=a.slice();
    for(let p=0;p<2;p++)for(let z=0;z<2;z++){
      const i=2*p+z,j=2*c+(z^1);
      b[j]=Math.max(b[j],a[i]+d-((p^c)===z?0:l));
    }
    for(let z=0;z<2;z++){
      const floor=Math.max(b[z],b[2+z])-l;
      b[z]=Math.max(b[z],floor);b[2+z]=Math.max(b[2+z],floor);
    }
    const m=Math.max(...b);return [get(b.map(x=>x-m)),m];
  });
}
const p=[0,41,41,44,25,25,44,22,18,18,22,11,9,9,11];
const v=Array(S.length).fill(0);let reward=0;
for(let i=0;i<S.length;i++)for(const [j,m] of S[i].to){v[j]+=p[i];reward+=p[i]*m;}
for(let root=1;root<S.length;root++){
  const seen=new Set([root]),Q=[root];
  for(let s=0;s<Q.length;s++)for(const [j] of S[Q[s]].to)if(!seen.has(j)){seen.add(j);Q.push(j);}
  if(seen.has(0)||seen.size!==14)throw Error("not one recurrent class");
}
if(S.length!==15||v.some((a,j)=>a!==2*p[j])||p.reduce((a,b)=>a+b)!==340||reward!==458)throw Error("stationary certificate");
```

This is an exact asymptotic support law for wheel subsequences. It does not control the signs of consecutive actual primes or prove the Hardy–Littlewood triangle bound.
