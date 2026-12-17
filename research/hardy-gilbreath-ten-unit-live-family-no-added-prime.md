# One extra prime kills the entire infinite ten-unit 7# family

The [ten-unit 7# entropy census](https://github.com/eliottcassidy2000/math/blob/ab1a7c909d162f9859f97463f9fefbe453c9a156/research/gilbreath-cap-five-ten-unit-return-exact-entropy-and-live-states.md) leaves two distinct two-state components, with eight live 64-gap continuations at each state. Nevertheless **no member of this infinite family survives any one added prime q>7**. Every live block advances its *lifted* state by exactly 210 and visits a shared lattice position. Branching never avoids that arithmetic progression.

## Lift the component instead of using only its residue

The live states, encoded by `5x+g−1`, split into {337,357} and {370,372}. Respectively, their canonical lifted endpoints are x=67 or 71, and x=74 in both states. Enumerate the published 64-gap transition rule between live states, starting at those exact positions instead of first reducing them mod105. In each component the 16 live paths have the following two properties:

1. Each finishes at **210 plus the canonical lift of its destination state**. This includes every start–end pair and each of its four paths.
2. Each visits **74** within the block if the initial point counts. In the first component it is reached at step 2 in every path; in the second component it is the initial point itself.

Therefore an infinite path in either component, with initial lift translated by 105m, visits every point of
`74+105m+210j`, j≥0.
Modulo a prime q>7, that progression hits zero in the first q terms, regardless of the starting lift. In particular an infinite ten-unit cap-five tape on the 7# wheel cannot be lifted to the wheel with any one new prime. For a finite path the same obstruction applies if its continuation has already entered one of the two live components and is constrained to stay live through q full blocks. This is not a bound for all finite paths with deficit ten: they can leave the live component to terminate, and the claim is not about larger deficit budgets or actual primes.

## Exact replay of the lift check

The index 99 is the first next first-difference index after the original length-100 frontier. The source uses the same 64-periodic rule on subsequent blocks. The code checks the stronger fixed-position assertions on all live-state transitions.

```js
let d=[4];
for(let i=0;i<163;i++)
 d.push(((i===0?1:0)^((i&27)===26?1:0))?5-d.at(-1):d.at(-1));
const ok=x=>x%3&&x%5&&x%7;
for(const comp of [[337,357],[370,372]]){
 let count=0;const seen=new Map();
 for(const start of comp){
  function go(x,g,i,points){
   if(i===163){
    const z=5*(x%105)+g-1;
    if(!comp.includes(z))return;
    count++;seen.set(start+','+z,(seen.get(start+','+z)??0)+1);
    if(x!==210+Math.floor(z/5)||points[comp[0]===337?2:0]!==74)
      throw Error("incorrect lifted edge");
    return;
   }
   for(const h of [g-d[i],g+d[i]])
    if(h>=1&&h<=5&&ok(x+h))go(x+h,h,i+1,[...points,x+h]);
  }
  const x=Math.floor(start/5);
  go(x,start%5+1,99,[x]);
 }
 if(count!==16||seen.size!==4||[...seen.values()].some(n=>n!==4))throw Error("bad census");
}
```

The two components still have positive entropy on 7#. Their common forced positions explain why that entropy can coexist with a uniform obstruction to adding a prime. The sieve constraint is a condition on cumulative lifted positions, not on gap-word counts.
