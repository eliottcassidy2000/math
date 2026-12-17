# Paley winding: which dual cycle lengths certify the best banks?

The [sparse winding ladder](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md) corrects errors on *physical edges*, with the cochain assumed face-closed. A bank has winding distance at least d exactly when it meets each essential simple dual cycle in at least d of its retained edges. Here we ask which lengths are needed to find **all** optimal banks, not to certify arbitrary bank sizes.

| Winding distance | Minimum reads | Pass essential lengths ≤6 | Pass lengths ≤8 | Pass lengths ≤10 (= full) |
|---:|---:|---:|---:|---:|
| 1 | 5 | 126 | 63 | 42 |
| 2 | 8 | 147 | 126 | 126 |
| 3 | 12 | 210 | 140 | 140 |
| 4 | 15 | 63 | 63 | 63 |
| 5 | 19 | 21 | 21 | 21 |
| 6 | 21 | 1 | 1 | 1 |

Each column has the same minimum read counts: the six-cycle test alone excludes any smaller bank. But it accepts 70 extra 12-read banks that **cannot** correct one error. At five reads, even the eight-cycle test accepts 21 extra banks: their shortest completely unread winding cycle has length ten. For example, take the bank omitting **01 03 04 06 12 13 14 15 16 23 25 26 34 35 36 45**. It completely misses the essential ten-cycle **01 03 04 06 15 16 23 25 26 45**, with period (-1,-2) in the original convention; no essential six- or eight-cycle is missed.

## Why there are only three families of essential hexagons

This also gives a geometric alternative to an optimal-bank search for the [equal-stride safe pair rule](https://github.com/eliottcassidy2000/math/blob/f1629e41d4e550841c508bcb5daade306e475076/research/paley-seven-noise-gluing-affine-orbit-and-three-cycle-law.md). Triangulate the integer coordinate plane by directions e1, e2 and e1+e2, and take the quotient by x+2y=0 mod 7. Primal faces have labels A_t=(t,t+1,t+3) and B_t=(t,t+3,t+2); their lifts are anchored at (x,y). A crosses to B at index shifts 0,-e2,+e1. Each pair of dual steps therefore moves an A by one of ±e1, ±e2, ±(e1+e2) unless it backtracks. The triangular-lattice norm is max(|x|,|y|,|x−y|). The only nonzero deck vectors of norm at most three are ±(1,3), ±(3,2), ±(2,-1).

Multiplication of primal labels by 2 lifts to the unimodular map e1↦e2, e2↦−e1−e2 and permutes the three deck directions up to sign. For (1,3) the three moves must be e2,e2,e1+e2 in some order; these are cyclic rotations of one word, and each move has a unique nonbacktracking two-edge lift. Starting at A_0, the first word produces the **prototype crossing set {01,03,23,25,45,05}**. Hence all essential hexagons are just its seven translates and the corresponding translates after multiplying by 2 or 4. Distinct starts and directions give 21 unoriented cycles.

Normalizing one omitted edge to 01, only six template hexagons contain it, and among the 20 possible second edges the only two absent from all six are **06 and 12**. This last statement can be checked by shifting the three six-element prototypes to put an edge onto 01; no longer cycles or bank census is involved. A two-edge omission is safe precisely when the missing edges take opposite equal steps through their common vertex. Indeed, longer cycles still have at least six retained edges after two omissions, and all banks missing even one edge have distance at most five since the templates cover the edges.

## Reproduction

Reuse K, E, C and pop from the cycle construction of the [original ladder replay](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md), replacing the final search with the code below. Check the known optimal omission size as well as the next size (by monotonicity, no larger omission can work). For cap 10 the counts match full certification, since the full constraint set is stronger and has the same counts.

```js
const caps=[6,8,10,14], sizes=[16,13,9,6,2,0];
const L=[...C.keys()], pc=new Uint8Array(1<<21);
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const out=caps.map(len=>{
 const S=L.filter(m=>pc[m]<=len);
 return sizes.map((k,i)=>{
  let hit=0;
  for(let m=0;m<pc.length;m++)if(pc[m]===k||pc[m]===k+1){
   if(!S.every(c=>pc[c&~m]>=i+1))continue;
   if(pc[m]>k)throw Error("larger omission bank");
   hit++;
  }
  return hit;
 });
});
if(JSON.stringify(out)!=="[[126,147,210,63,21,1],[63,126,140,63,21,1],[42,126,140,63,21,1],[42,126,140,63,21,1]]")throw Error("length frontier");

const root=["01","03","23","25","45","05"];
const F=new Set();
for(const a of [1,2,4])for(let b=0;b<7;b++){
 const W=root.map(s=>[...s].map(x=>(a*Number(x)+b)%7).sort().join(","));
 F.add(W.reduce((m,e)=>m|E.get(e),0));
}
const through=[...F].filter(m=>m&E.get("0,1"));
if(F.size!==21||[...F].some(m=>!C.has(m))||through.length!==6||
 K.filter(e=>!through.some(m=>m&E.get(e))).join(";")!=="0,6;1,2")throw Error("template check");
```

The [surface-neighborhood criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5fb7d7cf059271f853dc322e53cfc866ba92a35f/abstract-concepts/surface-observer-recovery-from-complement-genus-and-gluing-cycles.md) explains why only essential cycles enter. The [folded divisor-order bank](https://github.com/eliottcassidy2000/math/blob/dd7d2f9359acd618aa7f3f1dec3a2dfb0710e710/research/folded-multiplication-zero-mask-minimum-divisor-order-bank.md) is a second example of searching for a short separating family; unlike in that example, the shortest witnesses here do not always certify a bank of optimal size.
