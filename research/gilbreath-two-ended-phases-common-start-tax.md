# Two individually open Gilbreath phases can have no common start

The [two-ended phase exchange](https://github.com/eliottcassidy2000/math/blob/766ce78476c6f18b6bad37d5202dacc952e2acfa/research/gilbreath-two-ended-fixed-shift-phase-exchange.md) optimizes each phase separately. Fix the same half-gap shift a, let p>1033 be its least missing odd prime, and require the phase-0 and phase-4 packets also to have the **same start**. This is admissibility of the union of their marked endpoint sets. It does not assert that both are two different consecutive-prime strings from the same start.

Take the nominal pair of lengths from the old table: the deficits p−L are (6,2), (8,4), (2,6), (4,8) according to p mod 8. Then:

| p mod 8 | All residues of a that forbid a common start | Extra failures with both phases separately open |
|---|---|---|
| 1 | −35/4, −26, −11, −52/3, −13 | −35/4 |
| 3 | none | none |
| 5 | −35/4, −26, −20, −11, 52 | −11, 52 |
| 7 | none | none |

When a failure occurs, the exact minimum loss in **total** flat marks from the nominal pair is eight. Shorten the nominal longer packet by eight and keep its partner. At the three genuinely joint exceptions, shortening the shorter packet instead works only at the positive residue 52 in the p≡5 case. Thus that cell has two optimal one-step repairs; the other two joint cells each have only one. Individual failures plainly cannot be fixed by shortening the other packet.

## Proof

Use half-offsets. Both flat blocks are subsets of the same arithmetic progression with offset 35, so their union fills exactly the longer block. Mod an odd prime q not dividing a, write d_i=q−L_i. In the scaled coordinate the remaining d=min(d_i) holes are 6−d through 5. A head or right-strip mark at index j and offset b fills hole t precisely at a=(35−b)/(j−t). No such head or strip mark has b=35. There are at most 17 distinct head/strip marks (in fact at most 17 even before coalescing coincident right cells after indexing), so d>17 is automatically safe. The exact finite replay intersects the lists for the d holes; all compared fractions retain their distinctions modulo any prime above 1033. For q dividing a, the union of constant alphabets has ten values, and the only small odd primes needing explicit checks are 3, 5 and 7. Each misses a residue. The odd starting class avoids 2. This handles all primes and permits CRT combination on any finite bank.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]], R=[[51,65,75,87,95],[51,65,75,87,87]];
const expected={"6,2":["-35/4","-26/1","-11/1","-52/3","-13/1"],
 "2,6":["-35/4","-26/1","-20/1","-11/1","52/1"],
 "14,2":["-35/4","-26/1","-11/1","-52/3","-13/1"],
 "2,14":["-35/4","-26/1","-20/1","-11/1","52/9"]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function top(n){let u=1;n=Math.abs(n);for(let p=2;p<=n;p++)if(n%p===0){u=p;while(n%p===0)n/=p;}return u}
for(const q of [3,5,7])if(new Set([35,...H.flat(),...R.flat()].map(b=>b%q)).size>=q)throw Error("dividing prime");
for(const D of [4,12])for(const side of [0,1])for(let d=2;d<=17;d++){
 const ds=[d,d];ds[side]+=D;
 const E=H.flatMap((h,i)=>[...h.map((b,j)=>[j,b]),...R[i].map((b,j)=>[6-ds[i]+j,b])]);
 const rows=Array.from({length:d},(_,i)=>{
  const t=6-d+i;
  return E.filter(([j])=>j!==t).map(([j,b])=>{const a=35-b,c=j-t,g=gcd(a,c)*Math.sign(c);return [a/g,c/g]});
 });
 const A=rows.flat();
 for(const [a,b] of A)for(const [u,v] of A)if(top(a*v-u*b)>1033)throw Error("boundary");
 const Z=[...new Set(rows[0].map(r=>r.join("/")))].filter(z=>rows.every(r=>r.some(x=>x.join("/")===z))).sort();
 if(Z.join()!=((expected[ds.join()]??[]).sort().join()))throw Error("hole intersection");
}
```

This is the common-anchor counterpart of keeping the CRT buckets integral: checking both objects separately does not yet check their union.
