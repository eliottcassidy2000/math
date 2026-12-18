# A constant number of distinct tetrahedra covers arbitrarily long intervals

For every positive integer (R), there is an interval of at least (R^3) consecutive integers all represented by **79 pairwise distinct positive tetrahedral numbers**, with the same first and second index moments across the entire interval and total index (O(R)). The interval is constructed and not prescribed. This does not prove Pollock's five-term conjecture.

This combines the [15-slot repeated-index theorem](https://github.com/eliottcassidy2000/math/blob/a4c3fd9c152112257ed02be3d865a452be3e9e1c/research/pollock-fifteen-slot-fixed-moment-cubic-interval.md) with a three-tag packet and a finite distinct residue bank. The [rational-circle](https://github.com/eliottcassidy2000/math/blob/5d6c16f2733d89a4bb604b97a14d3652a4e61bfc/research/pollock-rational-circle-four-slot-banks-sublogarithmic-coverage.md) and [angular three-slot](https://github.com/eliottcassidy2000/math/blob/66084d4f71fcc883ad01a0ead6b2772b02ec3017/research/littlewood-pollock-growing-angular-three-slot-ladder.md) constructions have growing slot counts; here the extra bank fills only one *fixed* modulus, independent of the length sought.

## 1. Turn repeats into distinct residue tags

Write (J(x)=(x^3-x)/6), the tetrahedral number at ordinary index (x-1). Take the 15 triples in the replay below. They all sum to zero and have squared sum (2\cdot53599), with all 45 tags different and contained in ([-267,265]). The source is an Eisenstein norm shell: ((u,v,-u-v)) has squared sum (2(u^2+uv+v^2)). An unordered triple on this shell is determined by any one of its coordinates (the other two have fixed sum and product), so different unordered triples cannot share an integer.

Set (K=533). For the (i)-th source index (x_i), use the three indices (Kx_i+t) for tags (t) in triple (i). They are distinct even if every source index were equal: a collision would give equal tag residues modulo (K); the whole tag range has width 532. Positivity follows from (x_i\ge2).

Let (S=\sum_i x_i), (Q=\sum_i x_i^2), (J=\sum_i J(x_i)), and (Q_0=107198). The new first two moments are (3KS) and (3K^2Q+15Q_0). The new tetrahedral total is

```
3K³ J + [3(K³−K)+3K Q₀] S/6 + (sum of cubes of all tags)/6.
```

The last two terms are fixed on the repeated-index fiber. Thus the 45-slot distinct fiber represents an arithmetic progression of length (R^3), step (d=3K^3=454258311), and total index (O(R)). The all-distinct property is independent of the label order chosen for the original 15 slots.

## 2. Cover exactly the fixed step, using 34 more slots

Take two copies of the earlier [13-consecutive, eight-distinct seed](https://github.com/eliottcassidy2000/math/blob/42f61a2e34e85bfa843376085c9f025716d2be22/research/pollock-variable-scale-fifteen-digit-bank-and-distinct-thirteen.md) at scales 1 and 2. This covers length 109 because (8\le13) and (13+12\cdot8=109). Add three scaled copies of the six-distinct fiber (S=213,Q=9563), whose verified chain from 75634 to 84826 has width 9192 and maximum gap 36; the replay finds 1103 different totals in this chain. At scales 1, 6 and 38, the new lengths are 9301, 1994773, 506378197, respectively. At each step the largest scaled gap is at most the old length, so there is no hole. The finite chain is also a radix-\(256\tfrac13\) witness for the earlier growing-slot method, independent of [the six-slot radix 193.75](https://github.com/eliottcassidy2000/math/blob/47bcc1f373ca9a29c34d0530f02ec234ffb44af4/research/heraclitus-pollock-six-distinct-slot-gap-bank-and-exact-radices.md).

Translate each block past the maximum possible index in the previous blocks, starting beyond the largest tagged source index; translating a fixed-two-moment block changes all (J)-totals by the same constant. This keeps all 34 filler indices pairwise distinct, disjoint from the 45 tags, at cost (O(R)). The filler interval has more than (d) consecutive values, so adding it to the 45-slot progression leaves no holes. The resulting interval actually has length (d(R^3-1)+506378197\ge dR^3). Restricting to any (R^3) of these totals preserves all moments. The exponent (1/3) in the index cost is optimal since \(6\sum J(x_i)\le(\sum x_i)^3\).

## Source and mechanism ledger

- The [March spectral tiling split](https://github.com/eliottcassidy2000/math/commit/e91bd37efe4bfe1f5f8b13631be2dbf261aedaeb) is a reminder that a global score may hide the physical classes. Here (S,Q) deliberately do not retain identity; the tag modulo (K) does.
- The [July strong-interval tiling law](https://github.com/eliottcassidy2000/math/commit/d8b5bc2f370d6a39c634f0261cb071970a0d108a) suggested testing overlap rather than demanding consecutive digit positions. The arithmetic criterion here is scaled gap at most the old interval length.
- The [October projected-cube witness separation](https://github.com/eliottcassidy2000/math/commit/dd40097e90435139210f1ac52a600ea8c952e9ef) suggests distinguishing a projection from its admissible witness class. The replay retains actual ordered positive triple pairs, rather than inferring realizability from total fiber size.
- The atlas's [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) and [height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) informed the gap and witness checks. The [six-slot necessary bound at cube-root height](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md) is unchanged. No claim that 79 is optimal.

## Exact replay for tags and residue bank

```js
const tags=[[-267,122,145],[-265,102,163],[-263,90,173],[-262,85,177],[-255,58,197],[-250,43,207],[-243,25,218],[-233,3,230],[-230,-3,233],[-218,-25,243],[-207,-43,250],[-197,-58,255],[-177,-85,262],[-173,-90,263],[-163,-102,265]];
if(tags.length!==15||new Set(tags.flat()).size!==45||
   tags.flat().some(t=>t< -267||t>265)||
   tags.some(t=>t.reduce((s,x)=>s+x,0)!==0||
                t.reduce((s,x)=>s+x*x,0)!==107198))throw Error("tag certificate");
function fiber(S,Q){
 const B=new Map, out=new Set, m=Math.floor(Math.sqrt(Q));
 for(let a=1;a<=m;a++)for(let b=a+1;b<=m;b++)for(let c=b+1;c<=m;c++){
   const q=a*a+b*b+c*c,s=a+b+c;
   if(q>Q||s>S)break;
   const key=s+","+q,row=[a,b,c,a**3+b**3+c**3]; if(!B.has(key))B.set(key,[]);
   B.get(key).push(row);
 }
 for(const [key,rows] of B){
   const [s,q]=key.split(",").map(Number);
   for(const a of rows)for(const b of B.get((S-s)+","+(Q-q))||[])
     if(a[2]<b[0])out.add((a[3]+b[3]-S)/6);
 }
 return [...out].sort((x,y)=>x-y);
}
const a=fiber(213,9563).filter(x=>x>=75634&&x<=84826);
if(a[0]!==75634||a.at(-1)!==84826||Math.max(...a.slice(1).map((x,i)=>x-a[i]))!==36)throw Error("digits");
const d=3*533**3, L=[109];
for(const t of [1,6,38]){
 if(36*t**3>L.at(-1))throw Error("hole");
 L.push(L.at(-1)+9192*t**3);
}
if(L.at(-1)<d)throw Error("seed too short");
if(a.length!==1103||L.at(-1)!==506378197)throw Error("unexpected replay");
```
