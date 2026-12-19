# One more right column excludes the Rule 30 gap-share extremizer

Suppose the stationary center of the actual Rule 30 impulse eventually alternates. In a block of m complete retained-mark gaps in that tail, let K count gaps with three zero samples and let L be the total duration in zero-phase sample intervals (physical duration 2L). Then

    m − 4K ≥ m/77 − O(1),
    L − 13K ≥ L/77 − O(1).

In particular the limiting upper gap share is **19/77**, and the limiting upper physical-time share is **304/1001**. These are strict improvements to the 21-column limiting bounds, not claims of optimality at width 22. The proof is still conditional on center alternation; it does not exclude alternation.

## The critical loop dies at width 22

The [21-column critical-set theorem](https://github.com/eliottcassidy2000/math/blob/3ed67e7061588ca614ea38d7667d3a83b530a129/research/rule30-width21-unique-gap-three-extremizer-and-stability.md) has a unique critical cycle with label word 3411, in any rotation. There is an exact finite obstruction after imposing column +22 as well. Allow the boundary at +23 to be arbitrary at every tick. At the initial marked zero phase allow every 22-bit right state with bit +1 equal to one. Update twice with center values 0 then 1 and choose the two boundary bits independently. At each phase retain exactly the states carrying the prescribed next mask bit. The first empty subset in each rotated critical word is:

| Repeated phase | Last complete gaps still possible | Duration of those gaps in sampled intervals | First empty sample relative to start |
|---|---:|---:|---:|
| 3411 | 10 | 35 | 37 |
| 4113 | 13 | 44 | 46 |
| 1134 | 12 | 39 | 41 |
| 1341 | 11 | 37 | 39 |

The failure is at a required mark in each case, not an optional terminal zero. The replay iterates full state sets, not a heuristic chain of representative rows or a periodic boundary at +23. At width 21, starting from phase 3411, the subset returns exactly after 39 and 52 sampled intervals, certifying the difference in depth. Every actual width-22 history projects to a width-21 history, so an adjacent run of critical width-21 edges along it has at most 13 gaps and spans at most 44 sampled intervals.

## A linear deficit from finite exclusion

Let O be the number of off-critical edges on the width-21 path for this mask. Every gap is between one and four zeros, so every off-critical gap consumes at most five sampled intervals. Decomposing the path into O+1 critical runs and O other edges gives

    m ≤ 13(O+1)+O,       L ≤ 44(O+1)+5O.

Let S₁,S₂ be the summed nonnegative slacks for weights 4·1{g=3}−1 and 13·1{g=3}−(g+1) from the [width-21 certificate](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md). Its second potentials give S₁≥(2O−82)/11 and S₂≥(7O−301)/11. Each slack differs from the corresponding deficit by a bounded endpoint-potential difference. Therefore

    m − 4K ≥ (2/11)(m−13)/14 − O(1),
    L − 13K ≥ (7/11)(L−44)/49 − O(1).

This yields the stated bounds. It is different from the [moving-edge logarithmic deficit](https://github.com/eliottcassidy2000/math/blob/663a300bb2abb89d863416b7d6bad22cffb30ea3/research/rule30-alternating-center-logarithmic-deficit-and-critical-lift.md): a finite extra right update already forces departures at positive density, without needing aperiodicity from the actual left rim. Log-budget counts and the [all-depth pole law](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) are valid at width 21, but their extremal band does not transfer to width 22.

## Node replay

```js
function check(w,word,lim=20){
 const N=1<<w,M=N-1,top=N>>1,marks=new Uint8Array(N);
 const F=(x,c,b)=>(((x<<1)|c)^(x|(x>>1)|(b?top:0)))&M;
 let P=Uint32Array.from({length:N/2},(_,i)=>2*i+1),t=0,last=0,repeat=null,old=null;
 function step(b){
  t++;const T=[];
  const add=v=>{if((v&1)===b&&marks[v]!==t){marks[v]=t;T.push(v);}};
  for(const z of P){
   const x=F(z,0,0),y=F(z,0,1);
   add(F(x,1,0));add(F(x,1,1));
   if(x!==y){add(F(y,1,0));add(F(y,1,1));}
  }
  P=Uint32Array.from(T);return P.length;
 }
 for(let g=0;g<lim;g++){
  for(let j=0;j<Number(word[g%4]);j++)if(!step(0))return [g,last,t,"zero"];
  if(!step(1))return [g,last,t,"mark"];
  last=t;
  if((g+1)%4===0){
   P.sort();if(old?.length===P.length&&old.every((x,i)=>x===P[i]))return [t-13,t,P.length];
   old=P;
  }
 }
 throw Error("inconclusive");
}
const outcomes=["3411","4113","1134","1341"].map(s=>check(22,s));
if(JSON.stringify(outcomes)!==JSON.stringify([[10,35,37,"mark"],[13,44,46,"mark"],[12,39,41,"mark"],[11,37,39,"mark"]]))
 throw Error(JSON.stringify(outcomes));
if(check(21,"3411").join()!=="39,52,291")throw Error("lower width");
console.log(outcomes);
```
