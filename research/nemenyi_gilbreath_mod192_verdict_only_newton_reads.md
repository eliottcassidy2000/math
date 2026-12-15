# Verdict-only Newton reads on the mod-192 Gilbreath guard

The [exact mod-192 collar](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) has 545 placements of a spare unit of size M=192, of which only j=−135 and j=104 fail. Its [named-label reduction](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) has four boundary cuts. This note distinguishes three observers: the full polygon after *translations only*; the determinant slope sum reduced modulo a public modulus; and the full polygon with bounded local reflection allowed. Exact privacy here means exactly two possible published values on the promised fiber, one per verdict, not cryptographic privacy or an assertion about side channels.

## Four indispensable labels

Write the cuts as x=(−136,−135,103,104) in order and b_i(j)=1 if j>x_i. The raw label at x_i is U_i−192 b_i(j), where U_i is its larger possible value. This orientation is **the same on both sides** of the donor: on the left, increasing j past x_i removes an extra unit, and on the right it introduces a deficit. At every adjacent pair of placements, exactly one variable raw label changes: the label at their intervening cut. Across each of the four verdict-changing adjacencies, any sound function of raw labels must therefore use that very cut. This is a lower bound of four physical label inputs, even if their outputs are combined.

## Why integral translations cannot hide the three passing bands

Allow any fixed nonnegative number of copies of each named raw-label slope, with an arbitrary fixed integral shift on each copy, as in the [shifted-copy Newton model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/60c82a88d4b48f6aecfceee37b66c42bbb474acf/notes/project04-named-newton-separately-shifted-triangle-copies-linear-rank.md). The sum of all slopes is a fixed constant plus a nonnegative linear combination of the raw labels. It strictly drops at every required verdict boundary, because all copies of the changing label drop by 192. Consequently the full polygon distinguishes all five bands, no matter how its individual slopes overlap. A raw translation-only polygon cannot be verdict-only. This already follows from its total slope sum, without trying to decode the individual shifts.

## A determinant projection with an exact rank/modulus tradeoff

Keep only the total slope sum modulo n, after removing the public constant. Let w_i be the aggregate positive copy count at cut i. Up to a change of overall sign the observable is 192 Σ w_i b_i modulo n. If other raw positions are included, their step sizes must be zero modulo n on any adjacency inside a passing band; they can be discarded without affecting the projected verdict.

Put m=n/gcd(n,192). A nontrivial two-valued verdict requires m≥2. For the checked cuts, the exact congruences on weights are
```
(w1,w2,w3,w4) = (u,−u,u,−u) mod m,  u≠0 mod m.
```
Indeed the five consecutive prefix sums must be 0,u,0,u,0 modulo m. The cheapest positive pair of representatives for u,−u sums to m, so the exact minimum total rank in unit-label copies is **2m**. This is attained at every modulus with m≥2. In particular the **Pareto frontier (raw modulus, rank)** is:
```
(5,10), (9,6), (128,4).
```
For n=5 use weights (1,4,1,4); for n=9 use (1,2,1,2); for n=128 use one copy of each label. No modulus below 5 distinguishes a multiple of 192 from zero; no modulus below 9 has effective order 2 or 3; order 2 first occurs at n=128. If public normalization by 192 is performed first, the optimal projection is simply parity. This is the same invariant as summing the two forbidden gap lengths, but it explicitly prices raw shifts and only publishes the remainder, not the sum or its polygon.

## Two full polygons using bounded reflection

If one is allowed to normalize the four labels to bits and replace bits 2 and 4 by their complements, read the untagged scores
```
b1, 1−b2, b3, 1−b4.
```
Their polygon has 2+bad unit slopes and the other slopes zero, since b1−b2+b3−b4=1 exactly at the two forbidden placements. It therefore has exactly two possible complete outputs, and uses the minimum four input slots and four unit ranks. This new operation is reflection of a bounded slope; it may be implemented on the known two-depth promise by inversion followed by a fixed offset that restores integrality. It is **not** an integral translation on arbitrary unbounded depths. A trusted or exact determinant remainder is also not a claim about resistance to faults in constituent labels.

## Replay of the 545 placements

```js
const cuts=[-136,-135,103,104],M=192,x0=1294268491;
function prime(n){if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>1;}
const P=new Map([[0,x0]]);
for(const dir of [-1,1]){let n=x0;for(let x=dir;Math.abs(x)<=136;x+=dir){do n+=2*dir;while(!prime(n));P.set(x,n);}}
const residues=(a,n)=>((a%n)+n)%n;
const test=[[5,[1,4,1,4]],[9,[1,2,1,2]],[128,[1,1,1,1]]];
let count=0;
for(let j=-264;j<=280;j++){
 const b=cuts.map(x=>Number(j>x)),bad=Number(j===-135||j===104);
 count+=bad;
 const u=cuts.map(x=>P.get(x)+(x<1?M:0));
 const raw=u.map((y,i)=>y-M*b[i]);
 const v=b[0]+(1-b[1])+b[2]+(1-b[3]);
 if(v!==2+bad)throw Error("reflected shape");
 for(const [n,w] of test){
  const y=w.reduce((s,c,i)=>s+c*(u[i]-raw[i]),0);
  if(residues(y,n)!==residues(M*bad,n))throw Error("checksum");
 }
}
if(count!==2)throw Error("bad placements");
const gcd=(a,b)=>b?gcd(b,a%b):a;
let best=Infinity; const out=[];
for(let n=2;n<=256;n++){
 const m=n/gcd(n,M);
 if(m>1 && 2*m<best){best=2*m;out.push([n,best]);}
}
if(JSON.stringify(out)!=="[[5,10],[9,6],[128,4]]")throw Error("frontier");
```

The structural move is to project an exact comparison to its **verdict quotient**. Retaining the full marked slope carrier can solve localization but makes it impossible to hide the pass/pass distinction. The bounded reflected read and the residue projection pay for exactly one bit of distinction on this finite chart. None of these constructions supplies the cap at Gilbreath's infinite leading-one wall.
