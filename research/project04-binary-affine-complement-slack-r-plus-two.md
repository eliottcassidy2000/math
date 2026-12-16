# Binary projective readings: the exact next near-ceiling diagonal

Extend [Weil's affine complement budgets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9cb47303da2e3394cbfa2ce3cc5880a215d41a04/sources/project04-binary-projective-near-ceiling-affine-complements.md). Sign rank is r≥4, the rational base is known, one common scale is unknown, and each selected binary character is read once. At desired sheet distance 2^(r−1)−(r+2), let M be the largest number of distinct characters that can be left unread.

| r | 4 | 5 | 6 | 7 | 8 | 9 | 10 | r≥11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M | 10 | 10 | 12 | 12 | 12 | 13 | 16 | r+4 |

The exact read budget is 2^r−M. In particular the exceptional ranks 8 and 9 reappear in the *complement* problem: they miss the three-extra-omissions rail because a rank-four check bank cannot omit exactly one or two distinct nonzero syndromes. Rank 10 instead reaches four extra omissions.

## Proof

Let s=r+2. The unread labels meet each affine hyperplane in at most s points. If their number n>s, they affinely span; their affine evaluation code has length n, dimension r+1, contains the all-ones word, has dual distance at least three, and needs minimum distance at least d=n−s. Conversely these properties realize distinct unread labels: put the all-ones vector first in the generator and read the other r coordinates as label points. This is a condition on the code for the *omitted* labels, not the original read code.

By the [Griesmer bound](https://www.bitsavers.org/pdf/ibm/IBM_Journal_of_Research_and_Development/045/ibmrd0405M.pdf#page=1),
```
s ≥ r + Σ_(i=1)^r floor((d−1)/2^i).
```
Since d≥5 forces the first two summands to be at least 2 and 1, d≤4. For d=4 the parity-check rank is n−r−1=5; its columns are distinct nonzero points with no triple summing to zero. For d=3 the parity-check rank is 4 and the columns need only be distinct and nonzero. In both cases total XOR zero is the all-ones condition, and every nonzero linear functional must see at least three columns, the dual-distance condition.

Choose any independent set of check columns and put it in unit-column form by a single change of row basis. In rank 5 the only possible further columns have weight ≥3 (there are sixteen), and in rank 4 they have weight ≥2 (eleven). The exhaustive replay below finds these complete lists:
```
rank 4, distance ≥3: attainable lengths 8,9,10,11,12,15;
rank 5, distance ≥4: attainable lengths 10,12,16.
```
The rank-four holes 13 and 14 have a direct proof: all fifteen nonzero vectors have total XOR zero; deleting one or two distinct ones changes it. Trying n=s+4 and then n=s+3 yields the upper rows in the table. For fallback n=s+2 the remaining ranks are 8,9 and ≥11. Use rank-three check columns with repetitions: for even n≥12 take four of each unit vector and fill with pairs of the first; for odd n≥13 take two of the first, four of each other unit, then one each of the first unit, second unit and their sum, and fill with pairs of the first. Each nonzero functional sees ≥3, the total XOR is zero, and no column is zero, so primal distance ≥2. This attains exactly the stated fallback. Repeated check columns are permitted and do **not** repeat omitted labels.

## Finite kernel for any fixed diagonal slack

More generally set s=r+a, a≥1. A candidate d=n−s satisfies ceil(d/2)−1≤a, hence d≤2a+2. The check rank is a+d−1≤3a+1. If r≥floor(log₂(2a+1)), the Griesmer constraint simplifies to (d−1)−popcount(d−1)≤a. Thus upper candidates for **every** rank at a fixed diagonal slack reduce to finitely many check dimensions depending only on the slack. Candidates d≥3 use distinct nonzero check columns and therefore can arise in only finitely many ranks; checking those finite menus needs no enumeration of large affine banks. The large-r fallback is the repeated check-column construction in the [previous bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9cb47303da2e3394cbfa2ce3cc5880a215d41a04/sources/project04-binary-projective-near-ceiling-affine-complements.md). This complements the [direct distance-four read budgets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/50439ba488bed4855467b7e11ca2c0877af157ee/sources/project04-binary-projective-sharp-distance-four-large-ranks.md), which optimize another code.

## JavaScript replay

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const fine=(P,h)=>P.reduce((x,y)=>x^y,0)===0&&Array.from({length:(1<<h)-1},(_,i)=>i+1).every(a=>P.reduce((n,v)=>n+(wt(a&v)&1),0)>=3);
function menu(h,d){
 const B=Array.from({length:h},(_,i)=>1<<i);
 const extra=Array.from({length:(1<<h)-1},(_,i)=>i+1).filter(v=>wt(v)>=d-1);
 const R={};
 function rec(i,P){if(fine(P,h)&&!R[P.length])R[P.length]=P.slice();
  for(let k=i;k<extra.length;k++){
   const w=extra[k];if(d>=4&&P.some(a=>P.includes(a^w)))continue;
   rec(k+1,[...P,w]);
  }
 }rec(0,B);return R;
}
const a=menu(4,3), b=menu(5,4);
if(Object.keys(a).join()!= "8,9,10,11,12,15")throw Error(JSON.stringify(a));
if(Object.keys(b).join()!= "10,12,16")throw Error(JSON.stringify(b));
const got=[];
for(let r=4;r<=20;r++){
 const s=r+2,n=s+2;
 if(b[s+4]){got.push(s+4);continue;}
 if(a[s+3]){got.push(s+3);continue;}
 const P=n%2===0?[...Array(n-8).fill(1),...Array(4).fill(2),...Array(4).fill(4)]
 :[...Array(n-11).fill(1),...Array(4).fill(2),...Array(4).fill(4),1,2,3];
 if(P.length!==n||!fine(P,3))throw Error(JSON.stringify([r,P]));
 got.push(n);
}
if(got.slice(0,7).join()!=="10,10,12,12,12,13,16")throw Error(got);

```

These are exact sheet-reading budgets in a marked characteristic-zero sign model, not arithmetic heights or absolute-shtuka reconstruction.

[Pinned absolute-shtuka note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc5b8ff2cd11f5504e0a5559577535437c3aaadc/sources/project04-projective-near-ceiling-next-diagonal.md).
