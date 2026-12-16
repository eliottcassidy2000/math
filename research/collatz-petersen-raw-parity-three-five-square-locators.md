# Raw Petersen class tests in three or five diagonal cells

**Result.** On either actual distance-12 Collatz rail, the rooted 30-wrap placement contains two pentagon-versus-complement classes that can be read in **three distinct table cells with one bad cell, or five with two**. These costs are exact even with feedback. One hidden table is chosen from all twenty candidates, allowing either history at each of the ten scales. The test recovers the pentagon class, not the exact table or the side of its merger. No baseline calibration depending on the hidden scale is required.

This does not undo the [third-strip exclusion for a literal Petersen incidence matrix](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md). The useful cells here are **outside every flip strip**. They are uninformative for telling which of the two histories at a known scale was taken. The raw quotient parity, often discarded as a nuisance baseline of the incidence test, is precisely what sees the pentagon class. The [actual-merger arithmetic and the distinction between raw and calibrated reads](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md) are separate from the graph decoder.

## Arithmetic proof

Use the triples (a,b,d) in the replay and orders m_i=(a_i M+d_i)/b_i on the positive rail. Take M=966441 modulo 371712. On the negative rail replace d by 12(a−b)−d and take M=1263819 modulo 371712. The two base roots add to 6·371712−12. Direct substitution verifies that the ten smaller orders are distinct and all are 297 or 1227 mod 1536 on the respective rail. The increments 371712 a_i/b_i are multiples of 1536, so this is an infinite progression on each rail with m_i/M tending to a_i/b_i. The rival order at site i is m_i+12.

There are two common open intervals of limiting product ratios t=P/M:
 
| Interval | Quotient vector for both histories at all ten scales | Class with odd quotient |
| --- | --- | --- |
| (21,234/11) | (21,11,8,17,20,16,11,7,14,6) | {0,1,3,6,7} |
| (2964/121,270/11) | (24,12,10,19,23,19,13,8,16,7) | {3,4,5,6,9} |

An entry (l,h) means exactly the intersection of the ten intervals q_i a_i/b_i < t < (q_i+1)a_i/b_i. The odd sites in the first interval form cycle 0–1–7–6–3–0. In the second they form 3–6–5–4–9–3. The complement in each case is also a pentagon. The classes need not be the same for the two intervals. For every fixed e and sufficiently large M on a given rail, choose 2e+1 consecutive integers k near the square root of tM at any interior rational t. Then (k,k) are distinct cells, k²/M tends to t, and both histories have the listed quotient vector. All cells lie in a square of radius O(√M), strictly within every table. The largest quotient is 21 or 24 respectively. This argument realizes actual integer products without a CRT lift for the products.

Since the modulus is odd, (k² mod m) mod 2 XOR (k² mod 2) is the quotient parity. The second bit is a known coordinate constant, not another report. Therefore each cell independently returns the class bit, with at most e reports corrupted globally; majority needs exactly 2e+1 distinct cells. For the lower bound, keep one hidden table from each class. An adversary can make the two histories answer identically whenever their correct bits agree and alternate which one pays whenever they differ. Through 2e reads, both remain possible with at most e errors, even if the queries depend on earlier answers.

## Finite replay

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const edges=Array.from({length:15},(_,i)=>i<3?[0,i+1]:
 i<9?[1+(i-3)%3,4+i-3]:[4+i-9,4+(i-8)%6]);
const C=[[0,1,7,6,3],[3,6,5,4,9]];
// Check complementary pentagons by connectivity, without choosing their order.
for(const c of C.slice(0,2)){
  for(const x of [c,Array.from({length:10},(_,i)=>i).filter(i=>!c.includes(i))]){
    if(x.some(i=>edges.filter(e=>e.includes(i)&&e.every(j=>x.includes(j))).length!==2))
      throw Error("not a pentagon");
  }
}
const Q=[[21,11,8,17,20,16,11,7,14,6],[24,12,10,19,23,19,13,8,16,7]];
for(const [neg,M,r,start] of [[false,966441,297,[4514,4866]],
                             [true,1263819,1227,[5162,5565]]]){
  const O=Z.map(([a,b,d])=>(a*M+(neg?12*(a-b)-d:d))/b);
  if(new Set(O).size!==10||O.some((m,i)=>m%1536!==r||!Number.isInteger(m)||
      (242*Z[i][0])%Z[i][1])) throw Error("merger progression");
  for(let j=0;j<2;j++)for(let k=start[j];k<start[j]+5;k++)
    for(let i=0;i<10;i++)for(const m of [O[i],O[i]+12]){
      const P=k*k, q=Math.floor(P/m);
      if(k>=m||q!==Q[j][i]||(((P%m)^P)&1)!==+C[j].includes(i))
        throw Error("cell or class");
    }
}
```

**Transfer limit.** Same-class agreement on the two histories is the feature here, not evidence of absolute orientation. To recover the hidden site, separate sites inside the same pentagon; to distinguish the two histories of a site, use a genuine strip. Two errors do not destroy these class locators, but that does not give a search through an unbounded bank of scales and says nothing about convergence.
