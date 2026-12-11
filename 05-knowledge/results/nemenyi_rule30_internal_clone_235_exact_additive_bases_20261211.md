# Exact additive bases of Rule 30 clone counts for the joint 2–3–5 cylinders

**Proved for the six internal-mark families.** One Hamilton count in the [joint 2–3–5 atlas](ramanujan_rule30_internal_clone_joint_235_atlas_20261211.md) sees only a small portion of target space, but additive composition with independent clone widths removes every local restriction. Exactly **three** counts suffice to hit every odd dyadic / arbitrary triadic / arbitrary quintic target at every finite precision, and exactly **four** to hit every even dyadic target with the two odd-prime targets arbitrary. These are minimal universal lengths within the six-mark bank: one count misses target cells, and two counts miss even coarse cells. No assertion is made that a sum is the Hamilton count of a single tournament or that all prescribed integers are attained.

Among the same six families, the smallest universal bank for three sums has **five** marks; for four sums it has **three** marks. All attaining banks of those sizes are listed below.

## Add the chart products before dropping depth

Name the atlas families in order A=(7,3), B=(8,4), C=(9,3), D=(10,4), E=(10,5), F=(11,1). Use a coarse cell in Z/64 × Z/3 × Z/5. In the table each fixed width phase is a product of local sets with independent depth. Decompose each mod-32 dyadic ball into two mod-64 balls, so every projected lane has a single coarse cell. Mark a lane regular at 3 or 5 if its local image is the whole residue ball modulo that prime. Higher congruence balls and square folds are not marked regular. The dyadic coordinate is always a full mod-64 ball after splitting.

When a tuple of lanes has at least one regular entry at 3 and at least one at 5 (not necessarily the same entry), its additive image is the entire coarse product cell. Indeed, at each prime choose values freely for other summands and use the regular summand to absorb the difference. The old within-lane CRT lemma combines the local choices for each summand into one width, arbitrarily large, independently for every summand. Thus this test certifies every simultaneously prescribed finite precision, including dyadic depths beyond 64. The same argument allows repeated marks.

Enumerate the 480 cells of the desired parity. A finite dynamic program retains separately the attained coarse cell and a two-bit flag saying which primes have a regular summand. For all six marks, it gives:

| Number of summands | Coarse cells attained | Full cells certified by flags |
|---:|---:|---:|
| 1 | 38 | 24 |
| 2 | 332 | 307 |
| 3 | 480 | 480 |
| 4 | 480 | 480 |

These flag counts are sufficient certificates, not an assertion that every unflagged cell for 1 and 2 fails to lift in full. The coarse counts themselves give the lower bounds on universal length.

## Smallest mark banks and why two shallow survivors fail

Replay over all 63 nonempty mark subsets. No bank of at most four marks is even coarsely universal for triple sums; no bank of at most two marks is coarsely universal for quadruple sums. The winning minimum-size banks, with both prime flags for every cell, are:

- Three counts: **ABCDE, ABCDF, ABDEF**.
- Four counts: **ABC, ABD, ACD, BCD, ABE, ACE, BCE, CEF**.

Two further banks pass the minimal-size *coarse* test but fail at the next precision:

- **BCDEF** with three counts. The cell (37 mod 64, 1 mod 3, 4 mod 5) can only use phase 0 of D and two phase-0 copies of E. The quintic local images there are C₀+100□₅ and D₀+50□₅, respectively, in the atlas notation. Since C₀≡122 and D₀≡66 mod 125, all sums in that cell are 4 mod 25. In particular the 9 mod 25 lift is impossible.
- **CDE** with four counts. At either of the cells (0 or 32 mod 64, 2 mod 3, 2 mod 5), all four summands must use D; their phases are (0,1,1,1) or (0,1,3,3). The phase-0 triadic fold has center −7−3·109²/464, which is 5 mod 9, while the odd phases are each 2 mod 9. All sums are 2 mod 9, excluding the 5 mod 9 lift.

There are no further minimal-size coarse winners. This is a sum/product/carry distinction: a combination of regular local charts lifts to an independent product, but a coarse apparent cover made solely from phase-locked charts can still leave a specific next digit absent.

## Replay

The script encodes the 24 stabilized phase rows from the atlas, with their dyadic splits, and checks all 63 subsets at lengths 1–4. It separately enumerates the possible phase multisets for both explicitly excluded next digits.

```js
// (dyadic residues, dyadic modulus, mod-3, mod-5, regularity flags).
// A bit 1 means a full mod-3 ball, bit 2 a full mod-5 ball.
const rows=[
 [[29,17,13,1],32,[1,0,1,0],[0,3,4,1],[3,3,3,3]],
 [[63,39,31,7],64,[1,2,1,2],[0,1,3,2],[3,3,3,3]],
 [[25,21,9,5],32,[2,1,2,1],[4,1,2,0],[3,3,3,3]],
 [[31,11,15,27],32,[2,2,2,2],[2,0,0,0],[0,2,2,0]],
 [[3,15,19,31],32,[1,2,1,2],[1,0,0,0],[1,3,3,1]],
 [[31,23,63,55],64,[2,2,2,2],[3,4,1,0],[2,2,2,2]]
];
const P=rows.flatMap(([X,m,Y,Z,F],r)=>X.flatMap((x,i)=>
 (m===64?[x]:[x,x+32]).map(w=>[w,Y[i],Z[i],1<<r,r+":"+i,F[i]])));
const idx=(x,y,z)=>(x%64*3+y%3)*5+z%5;
const dec=i=>[Math.floor(i/15),Math.floor(i/5)%3,i%5];
const pc=x=>x.toString(2).replaceAll("0","").length;
const exact=[],clean=[],coarse=[];
for(let mask=1;mask<64;mask++){
 const Q=P.filter(a=>mask&a[3]);let S=new Set([0]);
 for(let h=1;h<=4;h++){
  const T=new Set();
  for(const p of S){const [x,y,z]=dec(p>>2);
   for(const [a,b,c,,,f] of Q)T.add((idx(x+a,y+b,z+c)<<2)|((p&3)|f));}
  S=T;let N=new Set(Array.from(S,i=>i>>2)).size,F=[...S].filter(i=>(i&3)===3).length;
  if((h===3||h===4)&&N===480)coarse.push([h,mask]);
  if((h===3||h===4)&&F===480)clean.push([h,mask]);
  if(mask===63)exact.push([h,N,F]);
 }
}
function witnesses(mask,h,target){
 const Q=P.filter(a=>mask&a[3]),m=new Set(),key=idx(...target);
 function rec(first,k,x,y,z,L){
  if(!k){if(idx(x,y,z)===key)m.add(L.slice().sort().join(","));return;}
  for(let i=first;i<Q.length;i++){const [a,b,c,,id]=Q[i];rec(i,k-1,x+a,y+b,z+c,[...L,id]);}
 }
 rec(0,h,0,0,0,[]);return [...m].sort();
}
const emit=(h,X)=>{const c=X.filter(z=>z[0]===h).map(z=>z[1]),b=Math.min(...c.map(pc));return c.filter(j=>pc(j)===b)};
for(const [h,out,X] of [[3,[31,47,59,62],coarse],[3,[31,47,59],clean],[4,[7,11,13,14,19,21,22,28,52],coarse],[4,[7,11,13,14,19,21,22,52],clean]])
 if(JSON.stringify(emit(h,X))!==JSON.stringify(out))throw Error([h,out]);
if(witnesses(62,3,[37,1,4]).join(";")!=="3:0,4:0,4:0")throw Error("mod 25 exception");
for(const x of [0,32])if(witnesses(28,4,[x,2,2]).join(";")!=="3:0,3:1,3:1,3:1;3:0,3:1,3:3,3:3")throw Error("mod 9 exception");
console.log({exact,triple:emit(3,clean),quadruple:emit(4,clean)});
```
