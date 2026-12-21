# Which order-three symmetries force the 120 clock by fixed pairs?

**FINITE-EXACT modulo test.** Extend [Littlewood's simultaneous five-cycle-of-triples action](https://github.com/eliottcassidy2000/math/blob/b16cb5f8a4d4e03c242d4ea31145cd4d3ef11622/research/littlewood-gilbreath-row155-order-three-symmetry-forces-120-clock.md) across the product of within-shore permutation groups. Let a mark whether the A quartet has one 3-cycle, f count 3-cycles on the six free words, and l,r mark 3-cycles on the two anchored triples. Conjugation lets us choose standard representatives, and the order-three actions cannot exchange the two shores. Excluding the identity there are 23 types in this enumeration (before identifying left-right pairs).

The fixed-word pair equations **together with the length equation modulo 3** force 3|D exactly for the following types:

> Rotate the A quartet, and additionally rotate either anchored triple or both free triples.

Thus the fixed-pair test alone rules out distance 2240 for ten types, including both single anchored-triple rotations paired with the A rotation. Rotating just A or just an anchored triple does not fail this modular test. Passing the test is **not** a construction: nonfixed pair equations, cut inventories, and integrality may still exclude the type. The unrestricted 2240 bound does not change.

## Reduction

Normalize every cut at word 0, a fixed word for these actions. A fixed cut is constant on each 3-cycle. The other cut orbits have length three. Their contribution to total length and to each pair of fixed word labels vanishes modulo 3. On a uniform balanced bank the length equals 19D/10, hence length and common distance have the same residue modulo 3. If D is nonzero mod 3, scale the unknown multiplicities of the fixed cuts by D inverse, and require the normalized length sum and each fixed-pair separation sum to be one. This is a finite linear system over F3. Inconsistency forces 3|D and the usual four-space obstruction gives 120|D. Consistency means only that those residue equations do not exclude nonzero D.

## Exact replay

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const bit=x=>{let n=0;for(;x;x&=x-1)n^=1;return n};
const B=Array.from({length:32768},(_,m)=>W.map(x=>bit(x&m))).filter(v=>v.reduce((s,b)=>s+b,0)===10);
const A=[2,3,4], F=[[1,11,12],[15,16,17]], L=[10,13,14], R=[6,18,19];
const bad=[];
for(let a=0;a<2;a++)for(let f=0;f<3;f++)for(let l=0;l<2;l++)for(let r=0;r<2;r++){
 if(!a&&!f&&!l&&!r)continue;
 const T=[...(a?[A]:[]),...F.slice(0,f),...(l?[L]:[]),...(r?[R]:[])];
 const fix=W.map((_,i)=>i).filter(i=>!T.some(t=>t.includes(i)));
 const C=B.filter(v=>T.every(t=>t.every(i=>v[i]===v[t[0]])));
 const rows=[Array(C.length+1).fill(1),...fix.flatMap((x,i)=>fix.slice(0,i).map(y=>C.map(v=>v[x]^v[y]).concat(1)))];
 let rk=0;
 for(let j=0;j<C.length;j++){
  const i=rows.findIndex((row,h)=>h>=rk&&row[j]);if(i<0)continue;
  [rows[i],rows[rk]]=[rows[rk],rows[i]];
  if(rows[rk][j]===2)rows[rk]=rows[rk].map(x=>2*x%3);
  for(let h=rk+1;h<rows.length;h++)if(rows[h][j]){
   const q=rows[h][j];
   for(let k=j;k<=C.length;k++)rows[h][k]=(rows[h][k]+12-q*rows[rk][k])%3;
  }
  rk++;
 }
 const obstructed=rows.slice(rk).some(row=>row.at(-1)!==0);
 if(obstructed!==Boolean(a&&(l||r||f===2)))throw Error("classification");
 if(obstructed)bad.push(''+a+f+l+r);
}
if(bad.join()!=="1001,1010,1011,1101,1110,1111,1200,1201,1210,1211")throw Error("inventory");
```
