# Sharp common-window Prouhet libraries: 10 slots or 14 marks

The [14-mark, 21-separate-slot theorem](https://github.com/eliottcassidy2000/math/blob/821295022002034bb132c66caa8340554adb5ded/research/prouhet-universal-14-mark-sharp-second-moment-switch.md) charges the two trials on disjoint windows. If they are **alternative switches on the same window**, the exact Pareto corner changes:
```
common window width 10, total template marks 16;
common window width 12, total template marks 14.
```
No universal library of any number of binary templates fits width 9. No 14-mark library fits width 11. “Total marks” sums support sizes with multiplicity across templates; the templates may use some of the same physical positions. No claim about simultaneous application of the overlapping switches is made.

## Constructions and universal arithmetic

Write [n]_z=1+z+...+z^(n−1). The width-10 pair uses step lists (1,2,4) and (1,3,5), i.e. products of (1−z^s). Their quotients by (1−z)^3 are [2]_z[4]_z and [3]_z[5]_z. They each have eight distinct marked positions. The width-12 pair uses (1,4,5) and (1,3,7), with quotients [4]_z[5]_z and [3]_z[7]_z. In (1,4,5), the term at exponent 5 cancels and six positions remain; the other has eight. Starting both at position zero in one length-twelve window uses ten distinct physical positions (four shared positions), not fourteen simultaneous reads.

For any radix b≥2, gcd([a]_b,[c]_b)=[gcd(a,c)]_b, since both geometric sums divide (b^a−1),(b^c−1) by the same b−1. Each length in the first quotient is coprime to each length in the second, in both constructions. Thus the two jumps have gcd exactly (b−1)^3. All switch coefficients are 0 or ±1 and the factor (1−z)^3 preserves each color's moments through degree two. These are sharp universal integer libraries, not prime-weighted estimates.

## Finite width obstructions

Trim every template so its smallest mark is zero. Enumerate disjoint positive and negative subsets of the width window, equally large with equal sums and square sums. Overall sign does not matter. At width at most 9 **every** template has jump divisible by 3 at radix two, so no library there works. At width at most 11 the fourteen-mark lower bound forces precisely one six-mark and one eight-mark template, by the cited sharp-mark proof. Every such pair still has jump gcd >1 at radix two. At width at most 12 exactly one pair of the trimmed 6+8 templates passes radix two: the displayed (1,4,5),(1,3,7) pair up to signs. Sharpness at width ten with 16 marks follows since all mark counts are even. The data are small enough to replay directly:
```js
function census(n,w){
 const M=new Map(), out=[];
 for(let s=1;s<(1<<n);s++){
  const A=[];for(let i=0;i<n;i++)if(s>>i&1)A.push(i);
  if(A.length!==w)continue;
  const k=[A.reduce((s,x)=>s+x,0),A.reduce((s,x)=>s+x*x,0)].join();
  const t=M.get(k)??[];
  for(const [u,B] of t)if(!(s&u)&&((s|u)&1)&&((s|u)>>(n-1)&1))out.push([A,B]);
  t.push([s,A]);M.set(k,t);
 }
 return out;
}

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const J=([A,B])=>Math.abs(A.reduce((s,x)=>s+2**x,0)-B.reduce((s,x)=>s+2**x,0));
const upto=(w,k)=>Array.from({length:w},(_,i)=>i+1).flatMap(n=>census(n,k));
const all9=Array.from({length:4},(_,i)=>i+1).flatMap(k=>upto(9,k));
if(!all9.length||all9.map(J).reduce(gcd)!==3)throw Error("width nine");
for(const w of [11,12]){
 const rows=[];for(const a of upto(w,3))for(const b of upto(w,4))if(gcd(J(a),J(b))===1)rows.push([a,b]);
 if(rows.length!==(w===11?0:1))throw Error("fourteen-mark width");
 if(w===12&&JSON.stringify(rows[0])!=="[[[1,4,10],[0,6,9]],[[1,3,7,11],[0,4,8,10]]]")throw Error("unique pair");
}
```

## Why Fourier mixing can use an overlaid window

The [thick exact-moment proof](https://github.com/eliottcassidy2000/math/blob/9c719efb5954966b550e7e96835e871226a6d1f7/research/hardy-littlewood-moment-fiber-mixing-via-prouhet-switches.md) bounds each character separately, so a character may choose **one** of the two template types and use only that type on disjoint translates of the common window. The proof never needs both edits on the same physical digits. If the incoming phase after factoring the intrinsic (b−1)^3 has reduced denominator D, the two jump phases have reduced denominators whose lcm is D, since the quotient evaluations are coprime. In particular one type keeps denominator at least sqrt(D). That type supplies the block-switch contraction; small-denominator modes use the same elementary carry recurrence and the rare slow large-denominator modes are excluded by the same rational-spacing count, with fixed constants adjusted. Modes annihilating (b−1)^3 are genuinely determined by the exact colored moments: the difference of two such digit polynomials is divisible by (z−1)^3 over Z. This removes the apparent need to reserve slots for both types at once and leaves the conditional integer mixing argument intact on its forced coset (moduli coprime to b).

The cap-42 [coupled mixed defect](https://github.com/eliottcassidy2000/math/blob/f21398c69d3248e934aacd78d64b5bf5cdb5b69f/research/gilbreath-cap42-rectangle-path-distances-and-mixed-octal-defect.md) is a reason to keep the distinction explicit: overlapping alternatives for a Fourier read are not two independently writable axes of a physical mixed-radix switch.

## A parity proof of the width-nine lower bound

Put any width-nine configuration into positions 0,…,8. Equal square sums force the difference in odd-position counts to be divisible by four. If those counts are equal, the jump at b=2 is divisible by three. Otherwise one sign must take all four odd positions {1,3,5,7}, the other none. Their cardinalities cannot exceed four, so the other sign takes exactly four of the five evens. Equal sums force it to omit 4, but the even square sum is then 104 rather than 84. Thus no such unequal-parity template exists. This also covers all shorter windows without a census. For the 14-mark obstruction at width eleven the small scan has a compact arithmetic certificate: the only eight-mark jump not divisible by three at b=2 is 217=7·31, and the four possible six-mark jumps are 21,105,651,465 (the last is 15·31). Every pair therefore retains 7 or 31 unless it already retains 3.
