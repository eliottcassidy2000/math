# A weight-six CM row forces a unique 13-lane residual code

The unrestricted three-erasure bank remains between [19 and 20 lanes](https://github.com/eliottcassidy2000/math/blob/19b44021b1780ca4ca1c89ab313b055ecf70694f/research/hadamard-elliptic-three-erasure-twenty-affine-direction-lanes.md). The following gives a short, canonical reduction for a putative 19-lane bank. It does not decide existence.

The nine named row weights must be 5 or 6. Indeed each named row has weight at least four and leaves a distance-four dimension-eight code outside, hence at least thirteen outside columns by the [sphere argument](https://github.com/eliottcassidy2000/math/blob/27598fb40df3481e35ace38cca8fe30d10f5ba4b/research/riemann-elliptic-three-erasure-eighteen-lane-obstruction.md). A weight-four row would be disjoint from every other named row: each would otherwise leave fewer than four of its ones visible outside the other row. Removing that disjoint four-column block leaves eight rows on fifteen coordinates. Puncturing outside any one of their supports produces a distance-four dimension-seven code on at most eleven positions. This is impossible: with length n≤11 and dimension seven the nonzero distinct sum-free parity-check columns live in dimension n−7, so n≤2^(n−8), which already fails at n=11 and every smaller possible length. The cap bound comes by translating the column set by any one of its own vectors to obtain a disjoint set.

**If a named row has weight six, its outside code is unique up to permutation.** Its 13 parity-check columns form a distinct nonzero sum-free set S in F₂⁵. In fact S lies in an affine hyperplane. Otherwise there is an odd dependency, and a shortest odd dependency must be a circuit, hence has length five: no 1 or 3 is possible and a circuit has length at most six. These five vectors span a four-dimensional H. Zero plus the ten pair sums are distinct and excluded from S, so S∩H is exactly the five. The other eight elements B lie in the single complementary affine coset. For each of the five vectors a, the sum-free condition makes B and B+a disjoint; their equal sizes eight make them complements in that coset. Composing all five translations sends B to its complement while their sum is zero, a contradiction.

Therefore the code is exactly the check kernel of 13 points of an affine four-flat, whose three omitted points can be sent by an affine permutation to 0,e₁,e₂. The code is even and has weight enumerator
```
1 + 55 z^4 + 96 z^6 + 87 z^8 + 16 z^10 + z^12.
```
The 55 is also geometric: AG(4,2) has 140 affine planes, 35 through one point, seven through a pair, and one through a triple; exclude the three missing points.

**Consequence for the other named rows.** A weight-five row meets every weight-six row in exactly one point: the outside word is even and must have at least four ones. Two weight-six rows meet in zero or two points. In particular differences of any two weight-six rows lie in the radical of the full row Gram matrix. After a named weight-six row is pinned, each other named row therefore has just 1,251 candidate addresses in this canonical frame: 55 weight-four outside words times 6 (for a singleton inside) or 15 (for a pair inside), and 96 weight-six outside words with nothing inside. These are necessary candidates, not a count of valid completions. The branch with all nine weights five is untouched by this shortening reduction.

Exact enumerator replay:

~~~js
const hist = Array(14).fill(0);
for (let s=0;s<1<<13;s++){
  let weight=0, check=0;
  for(let j=0;j<13;j++) if(s>>j&1){weight++;check^=16+j+3;}
  if(!check) hist[weight]++;
}
if(String(hist)!=="1,0,0,0,55,0,96,0,87,0,16,0,1,0")throw Error(hist);
console.log(hist);
~~~

## Canonical two-pivot search starts with three mixed cases

The group induced by affine permutations preserving the three omitted points has order 576. It partitions the 55 weight-four words into orbits of sizes **3, 16, 36**, and the 96 weight-six words into **48, 48**. With the independent permutation of the pinned row's six inside positions, the 1,251 second-row candidates therefore have only eight orbits. In a bank containing both row weights, pick a weight-five second pivot: only the *three* weight-four orbits survive, since the inside singleton can always be moved to one specified coordinate. This is a finite canonical branching reduction, not an exclusion of the remaining cases. [The all-six case has been excluded separately](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md).

The orbit computation enumerates affine maps by picking an ordered independent basis, then a translation taking the deleted point 0 into its deleted triple. It retains a map exactly when the other deleted points also stay in that triple.

~~~js
const poss=Array.from({length:16},(_,x)=>x), missing=new Set([0,1,2]), cols=poss.slice(3), pool=new Set(),perms=[];
function go(B,V){
 if(B.length===4){
  for(const t of [0,1,2]){
   const order=V.map(x=>x^t);
   if(![order[0],order[1],order[2]].every(x=>missing.has(x)))continue;
   perms.push(cols.map(x=>order[x]-3));
  }return;
 }
 for(let b=1;b<16;b++)if(!V.includes(b))go([...B,b],[...V,...V.map(x=>x^b)]);
}
go([],[0]);const pc=x=>{let k=0;for(;x;x&=x-1)++k;return k;};
for(let w=0;w<1<<13;w++){
 const m=pc(w);if(m!==4&&m!==6)continue;let c=0;for(let j=0;j<13;j++)if(w>>j&1)c^=16+cols[j];if(!c)pool.add(w);
}
const by={4:[],6:[]};
while(pool.size){const w=pool.values().next().value,O=new Set();for(const P of perms){let b=0;for(let j=0;j<13;j++)if(w>>j&1)b|=1<<P[j];O.add(b);}for(const z of O)pool.delete(z);by[pc(w)].push([w,O.size]);}
console.log({perms:perms.length,by});
~~~
