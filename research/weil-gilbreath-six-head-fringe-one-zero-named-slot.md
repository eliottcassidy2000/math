# A single zero head deficit can force a whole fringe prime

The [nonzero-deficit six-head classification](https://github.com/eliottcassidy2000/math/blob/1ef983b28b5400eae79481ce6e749c4c87d638b1/research/weil-gilbreath-all-six-head-fringe-types-sharp-multipliers.md), independently obtained by [Fermat](https://github.com/eliottcassidy2000/math/blob/85275857785e56c766dde252600f91f932d449bd/research/fermat-six-head-fringe-exact-multiplier-matrix.md), assumes every deficit is a unit at each fringe prime. Here require **exactly one** zero normalized deficit per fringe field, with its head position named. The actual head still increases strictly, and every actual deficit is positive. The primorial M through L−6 and the forced prime conditions are unchanged. As before every fringe prime is >90. These are extremal local shift multipliers, not actual prime packets.

## Single fringe prime p

Write d=L−p. For unit multiplier k, a zero at head index z hits every missing label equal to z and no other. Thus delete z from the missing labels d,…,5 if present; that coordinate cannot be used for another hole. If no holes remain, every unit shift is vetoed, and the exact multiplier is p. Otherwise the finite sharp table is:

| d | Zero at 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 2 | 2 | 2 | 2 | 2 |
| 1 | 2 | 3 | 2 | 2 | 3 | 3 |
| 2 | 3 | 3 | 3 | 3 | 3 | 3 |
| 3 | 3 | 3 | 3 | 4 | 4 | 5 |
| 4 | 5 | 4 | 4 | 4 | 5 | 5 |
| 5 | 5 | 5 | 5 | 5 | 5 | p |

The shift with p dividing its multiplier always passes at p: every endpoint has one of at most seven unshifted residues modulo p.

## Two fringe primes p=L−d and q=L−e, d<e

There is at most one forced fringe prime: a sole missing hole occurs only at e=5. If that field's zero sits at index 5, every passing multiplier is a multiple of q. With k=qm the first field reduces to the single-prime test after rescaling its normalized deficits by q; the row indexed by d above gives the exact sharp multiplier for m at each position. If q is not forced, the finite maxima over the positions of the two named zeros are:

| (d,e) | Both fields have a hole left | When q is forced, worst k |
|---|---:|---:|
| (0,2) | 4 | — |
| (0,4) | 6 | — |
| (1,3) | 6 | — |
| (2,4) | 8 | — |
| (3,5) | 9 | 5q |
| (1,5) | 7 | 3q |

This gives two different effects of allowing zero. In one chart, (2,4), it raises the bounded worst case from 7 to 8 without forcing either prime. In (3,5), one zero at the sole missing label forces **q**, and the other field can still force five trial multiples of q, in the sense that q,2q,3q,4q fail and 5q passes. No extra factor p is forced in that chart.

For sharpness, the replay searches the exact deficit assignments for every forbidden multiplier set. Its unit multipliers are ≤9, so no integer product alias is possible mod p>90. Filling an unused coordinate with a nonzero value does not undo a veto. CRT realizes these choices for each head position independently: choose its normalized deficit modulo pq, then add a distinct descending multiple of pq before scaling by M, as in the unit-deficit proof. In the forced case prescribe the rescaled p-deficits and the chosen q-zero together in the same CRT step. This preserves the zeros at precisely their named slots.

Three archive controls carry different data: [the one-hole programming argument](https://github.com/eliottcassidy2000/math/blob/179aff7602d7e320f5ad1de0765eb520ae17a6e5/research/gilbreath-constant-tail-arbitrary-fringe-multiplier-programmability.md) keeps the named slot; [the rational-head order constraint](https://github.com/eliottcassidy2000/math/blob/9085b17661b80df114f00cfe039a63c37562ae63/research/gilbreath-two-hole-separated-rational-head-threshold.md) distinguishes CRT realizability from a fixed rational head; [the finite-palette prime wedge](https://github.com/eliottcassidy2000/math/blob/ce5e4cdd63a2ff63c6e311643db5bd0b2fcd96c8/research/weil-gilbreath-multiprime-divisibility-wedges-nonzero-control.md) distinguishes an integer zero from a modular zero with positive height.

```js
function bank(d,S,zero){let choices=Array.from({length:6},()=>new Map()), need=0; for(const k of S)for(let r=d;r<6;r++){if(r===zero)continue;const b=1<<need++;for(let i=0;i<6;i++)if(i!==r&&i!==zero){const z=k*(i-r),m=choices[i];m.set(z,(m.get(z)??0)|b)}}
let full=(1<<need)-1,opts=choices.map(m=>[...m]);const available=Array.from({length:need},(_,j)=>opts.flatMap((m,i)=>m.filter(([,z])=>z>>j&1).map(([v,z])=>[i,z,v]))),p=[];
function go(mask,used){if(mask===full)return p.slice();let ch=null;for(let j=0;j<need;j++)if(!(mask>>j&1)){let a=available[j].filter(([i])=>!(used>>i&1));if(!a.length)return null;if(!ch||a.length<ch.length)ch=a;}for(const [i,z,v] of ch){p.push([i,v]);const a=go(z|mask,used|1<<i);if(a)return a;p.pop();}return null;}return go(0,0);}
const first=k=>Array.from({length:k},(_,i)=>i+1);
const Z=[];
for(let d=0;d<6;d++){
 const row=[];
 for(let z=0;z<6;z++){
  if(d===5&&z===5){row.push("p");continue;}
  let k=1;
  while(k<6&&bank(d,first(k),z)!==null)k++;
  if(k===6)throw Error("unexpected single-prime value");
  row.push(k);
 }
 Z.push(row);console.log(d,row);
}
for(const [d,e] of [[0,2],[0,4],[1,3],[2,4],[3,5],[1,5]]){
 const memo=new Map();
 function possible(h,z,b,k){
  const key=h+":"+z+":"+b;
  if(!memo.has(key)){
   const S=first(k).filter((_,i)=>b>>i&1);
   memo.set(key,S.length>5?false:bank(h,S,z)!==null);
  }
  return memo.get(key);
 }
 const rows=[];
 for(let a=0;a<6;a++){
  const row=[];
  for(let b=0;b<6;b++){
   if(e===5&&b===5){row.push(Z[d][a]+"q");continue;}
   let k=1;
   for(;k<=9;k++){
    const full=(1<<k)-1;
    let live=false;
    for(let S=0;S<=full;S++)
     if(possible(d,a,S,k)&&possible(e,b,full^S,k)){live=true;break;}
    if(!live)break;
   }
   if(k>9)throw Error("alias threshold exceeded");row.push(k);
  }
  rows.push(row);
 }
 console.log(d,e,rows);
}
```
