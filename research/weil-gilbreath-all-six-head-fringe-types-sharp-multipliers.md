# All large-prime six-head charts: sharp worst multipliers

Following [the sharp two-prime nine example](https://github.com/eliottcassidy2000/abstract-structures/blob/6e8ed190d0a63fadd0329b5fe8895801465d5a70/abstract-concepts/constant-tail-two-prime-fringe-sharp-nine-multiplier.md), classify the other one- and two-prime charts. A strictly increasing six-entry head below a plateau is followed by L−6 flat entries. Let M be the odd primorial through L−6. Assume all unshifted values pass the primes dividing M, both head deficits and M are nonzero at the fringe primes, and every fringe prime is >90. A shift not divisible by M is ruled out by the full tail. All results concern the smallest locally admissible multiplier k for shift kM, maximized over heads of the indicated chart. They do not concern actual prime occurrence or change the original head's primorial-or-double theorem.

At a fringe prime p put d=L−p. Then d runs from 0 to 5, and the missing normalized tail marks are d,d+1,…,5. For a nonzero normalized head deficit D_i at position i, the head hits missing mark j at multiplier k just when D_i=k(i−j) mod p. The possibilities for one prime are:

| d | Sharp worst k | Witness normalized deficits |
|---:|---:|---|
| 0 | 2 | -2, 1, -1, -1, -1, 4 |
| 1 | 3 | -2, -4, -2, 2, -2, 2 |
| 2 | 3 | -2, -2, -2, -2, -2, 1 |
| 3 | 4 | -4, -4, -6, -6, 3, 2 |
| 4 | 6 | -20, -12, -6, -2, -5, 1 |
| 5 | 6 | -5, -8, -9, -8, -5, 1 |

Among six consecutive integers, at most two are coprime to 6, so there are at most two fringe primes. The chart is determined by their sorted d values. The two-prime data are:

| d pair | Sharp worst k | First-prime deficits | Second-prime deficits |
|---|---:|---|---|
| 0, 2 | 4 | -2, 1, -1, -1, -1, 4 | -4, -6, -6, -6, 2, 9 |
| 0, 4 | 7 | -12, 6, -6, -6, -6, 24 | -20, -12, -6, -2, -5, 1 |
| 1, 3 | 6 | -3, -3, -3, 2, -3, 3 | -20, -4, -4, -4, -5, 10 |
| 2, 4 | 7 | -2, -2, -2, -2, -2, 1 | -12, -12, -12, -10, -6, 5 |
| 3, 5 | 9 | -4, -4, -6, -6, 3, 2 | -20, -20, -18, -14, -8, 1 |
| 1, 5 | 8 | -2, -4, -2, 2, -2, 2 | -15, -16, -15, -12, -7, 1 |

Every row is an available chart. The twin pair 101,103 gives the rows with d differences two, at L=103 through 106; the gap-four pair 103,107 gives the others at L=107 and 108. For each p the chart fixes the hole count regardless of other residues. To realize the listed local deficits, use CRT independently for each named coordinate. If Q is the product of the fringe primes and r_i in [1,Q−1] is its normalized CRT deficit, take actual deficit M(r_i+(5−i)Q). With plateau equal to the first deficit, the head starts at zero and increases strictly, all deficits are positive, and the forced primes see only residue zero in the unshifted values.

## Complete finite upper test

It suffices to ask whether all of the first k multipliers can be vetoed, for the stated sharp bound k≤9. Products k(i−j) have absolute value at most 45; p>90 means integer equality and field equality agree, and a head cannot use zero by hypothesis. At any one hole j, its own coordinate cannot hit it, and each of the remaining five can hit it at at most one multiplier. Thus a prime cannot veto more than five multipliers from these first nine.

For a prescribed subset S of multipliers assigned to one prime, make one demand per pair (k,j) with k in S and j a hole. Each coordinate chooses one deficit, thereby covering the demands with that product. The exact backtracking picks an unmet demand, tries every unused coordinate and its forced deficit, and marks all the demands covered by that choice. It reaches a full cover iff the prime can veto S. For two primes enumerate all partitions of {1,…,k}; a double veto can be assigned to either prime, so the partition loses no feasible head. The four classes of archive marks behind this are [slot programming](https://github.com/eliottcassidy2000/math/blob/179aff7602d7e320f5ad1de0765eb520ae17a6e5/research/gilbreath-constant-tail-arbitrary-fringe-multiplier-programmability.md) for scheduling a single hole, the [named-hole rational fringe](https://github.com/eliottcassidy2000/abstract-structures/blob/0a0ed83fbe5fe97a4f97eaeb295e9da068359ba5/abstract-concepts/named-tail-holes-rational-fringe.md) for modular aliases, the [MC3 invisible heights](https://github.com/eliottcassidy2000/abstract-structures/blob/d254bcc516e21289a4963849f389db176f8edfc5/abstract-concepts/mc3-invisible-ghosts-are-exact-height-guards.md) for keeping a coordinate fixed across local tests, and the [physical prefix reversal](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) for distinguishing optimization of the shift from that of an actual start.

```js
function bank(d,S){let choices=Array.from({length:6},()=>new Map()), need=0; for(const k of S)for(let r=d;r<6;r++){const b=1<<need++;for(let i=0;i<6;i++)if(i!==r){const z=k*(i-r),m=choices[i];m.set(z,(m.get(z)??0)|b)}}
let full=(1<<need)-1,opts=choices.map(m=>[...m]);const available=Array.from({length:need},(_,j)=>opts.flatMap((m,i)=>m.filter(([,z])=>z>>j&1).map(([v,z])=>[i,z,v]))),p=[];
function go(mask,used){if(mask===full)return p.slice();let ch=null;for(let j=0;j<need;j++)if(!(mask>>j&1)){let a=available[j].filter(([i])=>!(used>>i&1));if(!a.length)return null;if(!ch||a.length<ch.length)ch=a;}for(const [i,z,v] of ch){p.push([i,v]);const a=go(z|mask,used|1<<i);if(a)return a;p.pop();}return null;}return go(0,0);}
const one=[[0,2,[-2,1,-1,-1,-1,4]],[1,3,[-2,-4,-2,2,-2,2]],[2,3,[-2,-2,-2,-2,-2,1]],[3,4,[-4,-4,-6,-6,3,2]],[4,6,[-20,-12,-6,-2,-5,1]],[5,6,[-5,-8,-9,-8,-5,1]]];
const two=[[0,2,4,[-2,1,-1,-1,-1,4],[-4,-6,-6,-6,2,9]],[0,4,7,[-12,6,-6,-6,-6,24],[-20,-12,-6,-2,-5,1]],[1,3,6,[-3,-3,-3,2,-3,3],[-20,-4,-4,-4,-5,10]],[2,4,7,[-2,-2,-2,-2,-2,1],[-12,-12,-12,-10,-6,5]],[3,5,9,[-4,-4,-6,-6,3,2],[-20,-20,-18,-14,-8,1]],[1,5,8,[-2,-4,-2,2,-2,2],[-15,-16,-15,-12,-7,1]]];
const first=k=>Array.from({length:k},(_,i)=>i+1);
const feasible=(d,S)=>S.length<=5&&bank(d,S)!==null;
const veto=(d,k,A)=>Array.from({length:6-d},(_,i)=>i+d)
 .every(j=>A.some((x,i)=>x===k*(i-j)));
for(const [d,k,A] of one){
 if(feasible(d,first(k)))throw Error("one-prime upper");
 if(!first(k-1).every(m=>veto(d,m,A))||veto(d,k,A))throw Error("one-prime witness");
}
for(const [d,e,k,A,B] of two){
 const S=first(k);
 for(let b=0;b<1<<k;b++){
  const U=S.filter((_,i)=>b>>i&1),V=S.filter((_,i)=>!(b>>i&1));
  if(feasible(d,U)&&feasible(e,V))throw Error("two-prime upper");
 }
 if(!first(k-1).every(m=>veto(d,m,A)||veto(e,m,B))||
    veto(d,k,A)||veto(e,k,B))throw Error("two-prime witness");
}
```
