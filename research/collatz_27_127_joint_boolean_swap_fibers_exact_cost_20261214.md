# Joint Boolean swap fibers at 27 × 127: five swaps are enough and necessary

The [Pascal shortest-path card](https://github.com/eliottcassidy2000/abstract-structures/blob/9e2393a520b9497adf540fffe22c82d23f50a878/cards/marked-ray-escape/pascal-carry-shortest-path-sparse-witnesses.md) distinguishes a single legal Boolean address from separate witnesses at each prime. For the [Rule 90–silent adjacent Collatz swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/7c971bcbcf7e4c8684a1e7c3eff446cc08ded1a5/abstract-concepts/collatz-adjacent-swaps-overlapping-rule90-mersenne-selector.md), the first 128 shortcut branch bits of 27 and 127 give a positive example of actual joint reachability, with an exact resource budget.

A baseline tape is the first 128 parity bits of the shortcut map, even x→x/2 and odd x→(3x+1)/2. Allowed moves are vertex-disjoint adjacent swaps of unlike baseline bits, each used at most once. The edited tape must be realized by a positive seed congruent to the baseline seed modulo 27·127. We record the endpoint after 128 steps.

| Baseline seed | Joint endpoint residues | Exact counts by minimum swap cost 0,1,2,3,4,5 |
|---|---|---|
| 27 | {1,2,4,5,8,10,11,13,14,17,20,22} mod 27 × every residue mod 127 | 1, 73, 434, 672, 285, 59 |
| 127 | {1,2,8,10,13,17,20,22,26} mod 27 × every residue mod 127 | 1, 101, 441, 407, 162, 31 |

The worst target in either reachable family takes exactly **five swaps**. This is a *target-dependent* set of swaps, not a predetermined bank whose every subset one may use. This distinction explains why the earlier seven- and eight-switch bank sizes do not contradict the sharp five-swap bound here.

## Why the two moduli separate, without relaxing the Boolean marks

A swap beginning at j changes the endpoint by 2^(−128) times ±2^j3^a modulo the product, where a is the number of odds after the pair. This follows by iterating the affine branch numerators, and simultaneous disjoint swaps do not change another pair's later-odd count. Hence the increments add exactly. The Rule 90 bit at depth 127 stays fixed because every swap toggles two entries and the entire Pascal row has odd entries.

Only the switches with fewer than three later odds affect the result mod 27. On the tape of 27 they start at 121,…,126; on the tape of 127 they start at 122,…,126. Enumerating physical disjoint choices within those suffixes gives the displayed mod-27 classes. Independently, the switches starting at 120 or earlier with three or more later odds span every mod-127 increment using at most two disjoint swaps. Two are sometimes necessary in this early reservoir. Their positions cannot overlap any suffix switch. This yields the product of projections using one actual Boolean assignment, not merely CRT on a mark. It also gives an upper bound of five since each suffix has a matching number of at most three.

The proof that five is necessary uses the full tape, including early/late neighboring conflicts. For each residue modulo 3429, keep a minimum edit count in each of two states: whether the last candidate edge was selected. The next edge conflicts with that one exactly when their start positions differ by one. Taking it contributes the residue increment and costs one; skipping costs zero. Induction over edges proves optimality and the histograms. No conclusion is made about general overlapping edits, unedited Collatz descent, a common *integer* endpoint, or the actual prime-2 wall.

## Replay

The test also reconstructs one legal positive CRT-lifted seed for every reachable state and checks its full parity tape and endpoint. Applying x↦−x to every step gives the sign-reflected statement for the odd branch (3x−1)/2 on **negative** seeds; it does not identify the positive minus-branch dynamics with the positive plus-branch dynamics.

```js
const M=3429, B=1n<<128n, inv=2572n;
const em=(x,m)=>Number((x%BigInt(m)+BigInt(m))%BigInt(m));
if(em(B*inv,M)!==1)throw Error("inverse");
const third=(2n*B+1n)/3n;
function tape(x){const b=[];for(let j=0;j<128;j++){
 const o=Number(x&1n);b.push(o);x=(o?3n*x+1n:x)/2n;
}return [b,x];}
function deltas(b){
 const edges=[];let a=0;
 for(let j=126;j>=0;j--){
  if(b[j]!==b[j+1])edges.unshift({j,a,w:em(BigInt(b[j]?1:-1)*(1n<<BigInt(j))*3n**BigInt(a)*inv,M)});
  a+=b[j+1];
 }
 return edges;
}
function opt(edges,m,start){
 let prev=-2, no=Array(m),yes=Array(m);no[start]=[0,0n];
 const better=(a,b)=>!b||(a&&a[0]<=b[0])?a:b;
 for(const {j,w} of edges){
  const A=Array(m),C=Array(m),bit=1n<<BigInt(j);
  for(let r=0;r<m;r++){
   A[r]=better(no[r],yes[r]);
   const z=(j===prev+1?no[r]:A[r]);
   if(z)C[(r+w)%m]=[z[0]+1,z[1]|bit];
  }
  no=A;yes=C;prev=j;
 }
 return Array.from({length:m},(_,r)=>better(no[r],yes[r]));
}
for(const [raw,residues,histogram] of [
 [27,[1,2,4,5,8,10,11,13,14,17,20,22],[1,73,434,672,285,59]],
 [127,[1,2,8,10,13,17,20,22,26],[1,101,441,407,162,31]]
]){
 const seed=BigInt(raw),[b,end]=tape(seed),E=deltas(b);
 const early=opt(E.filter(o=>o.a>=3&&o.j<=120),127,0);
 if(early.some(v=>!v)||Math.max(...early.map(v=>v[0]))!==2)throw Error("early coverage");
 const late=opt(E.filter(o=>o.a<3),27,em(end,27)).flatMap((v,r)=>v?[r]:[]);
 if(late.join()!==residues.join())throw Error("late classes");
 const count=[0,0,0,0,0,0],J=opt(E,M,em(end,M));
 for(let r=0;r<M;r++){
  const v=J[r];
  if(Boolean(v)!==residues.includes(r%27))throw Error("joint image");
  if(!v)continue;
  count[v[0]]++;
  const t=b.slice();
  for(let j=0;j<127;j++)if(v[1]&(1n<<BigInt(j))){
   const neighbor=(1n<<BigInt(j+1))&v[1];
   if(neighbor||b[j]===b[j+1])throw Error("illegal edit");
   [t[j],t[j+1]]=[t[j+1],t[j]];
  }
  let x=0n;
  for(let j=127;j>=0;j--)x=(t[j]?(2n*x-1n)*third:2n*x)&(B-1n);
  x+=B*BigInt(em((seed-x)*inv,M));
  if(x===0n)x+=B*BigInt(M);
  const [u,z]=tape(x);
  if(em(x-seed,M)||u.join()!==t.join()||em(z,M)!==r)throw Error("CRT witness");
 }
 if(count.join()!==histogram.join())throw Error("histogram");
}
```
