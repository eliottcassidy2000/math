# Edge-eight binary spikes need d+7 at infinitely many depths

[Hardy's first failure at depth 24](https://github.com/eliottcassidy2000/math/commit/0551d03da20bc54fc1a2e905253859166b26821d) has exact budget 29. The same relative-state automaton gives exact budget **51 at depth 44** and **83 at depth 76**. A 32-step zero-deficit reset then pumps the 44-step literal obstruction: at every d=44+32u the uniform budget is at least d+7. This does not establish a matching upper bound at all depths.

At d=44 use the 45-bit background
```
000000000100000000000001100000011001100110010
```
and put the extra amplitude H at index 8. The formal apex is H−51. The actual apex at H=49,50,51,52 is 2,1,0,1. To construct and check the word, start the eight relative columns at zero, take boundary binary input
```
11111111111111011111110111011111110011110000
```
and invert its triangular mod-2 Pascal transform to get the bits to the right of the spike. In a binary background, the ordinary difference update is XOR, so at time t the right trace is the XOR of these bits with indices i that are submasks of t. Its diagonal coefficient is one, giving a unique lift. Truncate the full board to the first d+1 bits after inversion: all later bits are outside this apex's dependency cone.

## The reset and infinite progression

At a phase divisible by 32 take zero relative state and use h=1 for the next 32 steps. The first seven columns return to zero at 16 and 32; column eight reads 8 and then 0. This is an exact finite transition check under the recurrence below. The deficit does not change and the boundary intercept drops by 32, since it subtracts h each step. All column slopes depend only on time modulo 16, so this block can be prefixed any number of times. After the Hardy-style 44-step suffix above the relative outcome is the same with an extra intercept decrease of 32u. Pascal inversion gives a literal binary board, with formal apex H−(51+32u). At H=50+32u it predicts −1, which cannot be an actual absolute-difference apex, proving the lower bound on the infinite progression.

## Finite exact check

Retain the minimum deficit at each relative state, as in Hardy's replay. The maximum cone debt up to d is the maximum of d and all live intercept debts seen through row d. The code below certifies d+7 as a sufficient budget at every d<=96. In particular it matches the pumped lower bounds at 44 and 76. Here are sample rows; a dash means no nonboundary live column at that last row.
```
depth  last-row excess  max cone debt  relative states
24 5 29 12246
31 5 36 92265
32 — 36 16408
40 4 44 20829
44 7 51 33050
47 7 54 136415
48 — 54 27372
56 5 61 31094
60 6 66 45693
63 6 69 185780
64 — 69 39880
72 4 76 43246
76 7 83 60146
79 7 86 240977
80 — 86 53914
88 5 93 56861
92 6 98 76153
95 6 101 302025
96 — 101 69612
```

```js
const K=8, states0=new Map();
function step(e,t,h){
 const v=e.slice();
 for(let j=1;j<=K;j++){
  const a=(j&t)===j,b=((j-1)&t)===(j-1);
  v[j]=a===b?Math.abs(e[j]-e[j-1]):(a?1:-1)*(e[j]-e[j-1])+h;
 }
 return v;
}
let e=Array(9).fill(0);
for(let t=0;t<32;t++){
 e=step(e,t,1);
 if(t===15 && e.join(",")!=="0,0,0,0,0,0,0,0,8")throw Error("mid");
}
if(e.some(Boolean))throw Error("reset");
for(let w=0;w<1<<K;w++)states0.set(Array.from({length:K},(_,j)=>(w>>j)&1).join(","),0);
let states=states0, cone=0;
for(let t=0;t<96;t++){
 const next=new Map();let loss=-Infinity;
 for(const [key,d] of states)for(const h of [0,1]){
  const v=step([0,...key.split(",").map(Number)],t,h), dd=d+1-h;
  for(let j=1;j<=K;j++)if((j&(t+1))===j)loss=Math.max(loss,-dd-v[j]);
  const p=v.slice(1).join(",");
  if(dd<(next.get(p)??Infinity))next.set(p,dd);
 }
 states=next;cone=Math.max(cone,t+1,t+1+loss);
 if(cone>t+8 || (t+1===44 && cone!==51) || (t+1===76 && cone!==83))throw Error(t+1);
}
```
The enlargement to all relaxed right traces is used for the upper bound; the Pascal inversion is used only to certify literal witnesses. These are perturbed binary backgrounds, not bounds on unperturbed prime gaps.
