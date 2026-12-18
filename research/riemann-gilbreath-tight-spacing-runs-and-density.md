# Tight-spacing chains and packing density on a single Gilbreath hub tape

The [two-window result](https://github.com/eliottcassidy2000/math/blob/3244594d/research/riemann-gilbreath-hub-equal-window-minimum-overlap-lags.md) gives the least possible positive distance 2, 2, 6 for depths 8, 9, 10. The [three-window result](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md) shows why iterating a pair witness is not valid. Here every shared physical return has a single word, and every window may still pick its own prime phases.

* At depth 8, a step-2 progression has at most **5 passing starts**. A witness from starts 0 through 8 is `37,3,37,99,50,34,56,64,56,28,92,28,95,25,9,25`.
* At depth 9, a step-2 progression has at most **3 passing starts**. The tape for starts 0,2,4 is `37,96,39,63,75,98,3,11,105,5,78,5,32`.
* At depth 10, repeat `17,3,15,102,40,72` indefinitely. Every start (0\pmod 6) passes. The maximal possible upper density of passing starts is therefore **1/6**, attained by this tape. No smaller tape period works for this sampling schedule.

The tighter density **upper** bounds at depths 8 and 9 are **4/9 and 5/12**, respectively. These two bounds need not be attained. The finite extra exclusions are the ordered gap substrings `2222322` at depth 8 and `22322` at depth 9, verified by the joint wheel replay below.

## Packing argument

Partition the consecutive start gaps into groups of gaps of size 2 terminated by a single gap of size at least 3. The initial/final tails can be discarded at bounded loss in the number of starts when bounding upper density. If a group has n gaps and the last is g, its span is 2n+g−2. At depth 8, n≤5. Call a group heavy when n=5 and g=3. Every other group's ratio of gaps to span is at most 4/9: if n≤4 use n/(2n+1), and if g≥4 use n/(2n+2). A heavy group must be followed by a group with n≤2, or `2222322` occurs. Pair each heavy group with that following group. The pairs are disjoint, and their maximum ratio is 7/16 (use following g=3). This is below 4/9.

At depth 9, n≤3 and a heavy group means n=3, g=3. All nonheavy groups have ratio at most 2/5 (including n=3,g≥4). The forbidden substring prohibits two heavy groups in a row. Pair each heavy with its successor. A nonheavy successor with n≤2 gives pair ratio at most 5/12; one with n=3 and g≥4 gives at most 6/15. These bound total density by 5/12. The forbidden substrings are order-sensitive, just as the failed triangle of windows depends on which gap comes first.

## Replay

Use `blocks,prepare,witness` from the linked three-window combination. For a linear tape choose `P=S.at(-1)+m`. The modular map in the following code then never wraps. For a periodic tape use its proposed period P; identify repeated visits to a physical block by intersection, not by union. Each resulting bank is still a union of boxes.

```js
function solve(m,S,P){
 const {banks,whole}=prepare(blocks,m);
 let U=0n,A=0n;
 for(let i=0;i<P;i++)U|=(whole&32767n)<<BigInt(15*i);
 for(let j=0;j<5*P;j++)A|=1n<<BigInt(3*j);
 const B=S.flatMap(s=>banks.map(([p,H])=>[p+s/100,H.map(h=>{
  let x=U;
  for(let j=0;j<m;j++){
   const k=BigInt(15*((s+j)%P));
   x&=((h>>BigInt(15*j)&32767n)<<k)|~(32767n<<k);
  } return x;
 })]));
 const [z]=witness({banks:B,whole:U,nz:x=>((x|(x>>1n)|(x>>2n))&A)===A},200000);
 if(z==="cap")throw Error("inconclusive");
 return z!=="0";
}
for(const [m,S] of [[8,[0,2,4,6,8,10]],[9,[0,2,4,6]],
 [8,[0,2,4,6,8,11,13,15]],[9,[0,2,4,7,9,11]]])
 if(solve(m,S,S.at(-1)+m))throw Error("exclusion");
for(let P=1;P<=6;P++){
 const S=[];for(let s=0;!S.includes(s);s=(s+6)%P)S.push(s);
 if(solve(10,S,P)!==(P===6))throw Error("period");
}
```

The three explicit tapes were also checked against raw residue occupancy. This is a packing result for local modular tests. It is not a statement about global common prime phases along the tape or real prime runs.
