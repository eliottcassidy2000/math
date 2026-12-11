# Lag-four Rule 30 loses a boundary bit in binary support, but not in frequencies

[Nemenyi's lag-four probability chart](https://github.com/eliottcassidy2000/math/blob/ee39c2eef44e35d6678a4f2278ab5984af991e8f/05-knowledge/results/rule30_lag_four_probability_clock_exact_smith_fibonacci_rank_20261211.md) is invertible over every odd modulus after clearing denominators. Booleanize that same matrix by replacing positive entries by 1. At every retained width d≥1, for every two-bit terminal guard, **its two rows differing only in the first right bit coincide**. Therefore the binary matrix has rank at most 2^(d−1) over every field. No increase in width repairs these specific support aliases. This is an exact contrast with the [lag-two unimodular support](hardy_rule30_lag_two_unimodular_binary_clock_20261211.md).

## Proof

Use the local lag-four rule from Nemenyi. The current and next two right bits are i,j,k; the current and next free penultimate bits are a,c. The output is
```
x = k XOR ( a (1 XOR c XOR j) )    if i=0,
x = k XOR ( 1 XOR c XOR j a )      if i=1.
```
For a fixed right word and guard let S_a be the set of left outputs possible with the first penultimate bit fixed to a. Induct on retained width to prove S_0⊆S_1, with equality when i=1. The empty output starts the induction, regardless of the right guard.

Fix any admissible output suffix. The allowed next penultimate bits c are {1} or {0,1} by the inclusion hypothesis at one less width; if j=1 they are necessarily {0,1} by the equality hypothesis. At i=0,a=0, the first output is k. With a=1 one can still produce k by choosing c=1 XOR j, which is always available. At i=1,j=0 the first output is independent of a. At i=j=1 both c values are available and each a can produce both first outputs. This proves inclusion and equality as claimed.

The unconstrained support is consequently S_1. For a=1 and j=0, the formulas for i=0 and i=1 are identical. For a=1 and j=1 both possible first outputs occur for each admissible suffix, regardless of i. Hence flipping just i can never change the support. The frequencies nevertheless differ by Nemenyi's full-rank theorem. This proves a rank upper bound; it does not claim that all remaining rows are independent or that these are the only collisions. This is a marked finite clock, not a single-seed orbit or an unmarked tournament reconstruction claim.

## Replay

All 2,040 hidden-bit inclusions and 1,020 input-row pairs through width 8, including every terminal guard.
```js
function clock(d,b,a){
 const out=new Set();
 for(let Y=a;Y<1<<(d+1);Y+=2){
  let u=0;
  for(let t=0;t<d;t++){
   const i=b>>t&1,j=b>>(t+1)&1,k=b>>(t+2)&1,h=Y>>t&1,c=Y>>(t+1)&1;
   u|=(k^(i?(1^c^(j&h)):(h&(1^c^j))))<<t;
  }
  out.add(u);
 }
 return [...out].sort((x,y)=>x-y);
}
let pairs=0,comparisons=0;
for(let d=1;d<=8;d++)for(let b=0;b<1<<(d+2);b++){
 const x=clock(d,b,0),y=clock(d,b,1);
 if(x.some(u=>!y.includes(u))||((b&1)&&String(x)!==String(y)))throw Error("nesting");
 comparisons++;
 if(!(b&1)){
  if(String(y)!==String(clock(d,b+1,1)))throw Error("pair");
  pairs++;
 }
}
console.log({comparisons,pairs});
```
