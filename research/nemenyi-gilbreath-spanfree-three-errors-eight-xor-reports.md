# Eight fixed XOR reports correct three span-free frontier errors

In the [span-free pooled model](https://github.com/eliottcassidy2000/math/blob/17deaa098a44e25d8444056d2d86ee0c852de2ee/research/erdos-gilbreath-spanfree-or-four-xor-five.md), all 43 third-row entries are reported and any three of the combined original and extra reports may be wrong. The goal is to recognize either reference tape; span is not supplied. Fixed XORs of Boolean tests on lower rows and prefix positions need **exactly eight extra reports** on the full prime wheel. One optimal bank uses 19 physical positions; no claim of minimum physical support is made. This corrects three corrupt *reports*, not three raw sensor failures before pooling.

## The span-free three-edit cube

From the target with offset 78, independently apply these edits at zero-based offset positions: 12→58, (16,17,18)→(82,88,96), and 46→288, replacing the terminal 292. All eight choices pass the full wheel, including all combinations. The seven third-row mismatch supports, in binary edit-mask order 1 through 7, are

    {8,12}, {12,16}, {8,12,16}, {42}, {8,12,42}, {12,16,42}, {8,12,16,42}.

Their sizes sum to 18. Any allowed raw address touches at most one edit: lower row 2 spans at most three original gaps, i.e. at most four consecutive positions, while the closest edit blocks start four positions apart (12 and 16). This is immediate for a position address. So on this cube an arbitrary per-address Boolean encoding is affine in the edit bits and XORs produce linear syndromes after subtracting the reference. Across the seven nonzero edit words, any one extra report contributes at most four to the sum of the seven distances. With three errors all seven total distances must be at least seven. Thus 18+4n≥49 and n≥8, even allowing overlaps and arbitrary Boolean encodings at each address. More generally this cube alone gives n≥ceil((14t−11)/4) for t≥2. The bound is sharp *on the cube* for every such t: assign column multiplicities (0,0,1,1,1,1,1) at t=2 or (0,0,1,1,2,2,2) at t=3 in edit-mask order, then add one copy of all seven nonzero columns for every two additional errors. Such a copy adds four to every distance. This does not on its own prove whole-register sharpness beyond three errors.

## Upper bank for the full model

Flatten addresses as the 46 gaps, 45 first differences, 44 second differences, then 46 positive-index anchored prefixes (omit the origin). At address i let its raw bit be 1 iff the value differs from both reference values there. Each pair [i,c] below puts the raw bit into the report positions given by the 1s of the eight-bit mask c:

```
[[5,229],[7,221],[8,108],[9,255],[10,254],[11,173],[15,105],[17,28],[24,145],[25,76],[29,194],[38,50],[39,100],[42,20],[43,10],[44,13],[45,251],[74,10],[99,14]]
```

On the full-wheel census exactly 69 tapes have third-row distance at most six, including the two references. Every rival has combined report distance at least seven under the above mask, and tapes farther away need no extra distance. The two references have identical report words by construction. Hence their radius-three report ball is disjoint from the radius-three ball of any rival.

## Replay

Run the [seven-erasure prefix replay](https://github.com/eliottcassidy2000/math/blob/d97b0d5194cbcc6db090e7412e99c22fe0123ddd/research/erdos-gilbreath-seven-erasure-prefix-repair-budgets.md) only through construction of R, with four changes: omit the span-292 pruning line, use cap six instead of seven, carry the first seven wheel primes instead of four incrementally, and omit its exact-span census assertion. Keep the final test at every prime through 47. Then run:

```js
const bank=[[5,229],[7,221],[8,108],[9,255],[10,254],[11,173],[15,105],[17,28],[24,145],[25,76],[29,194],[38,50],[39,100],[42,20],[43,10],[44,13],[45,251],[74,10],[99,14]];
const src=p=>{const g=D(p).map(x=>x/2),a=D(g);return [g,a,D(a),p.slice(1)].flat();};
const x=src(O),y=src(T);
const pop8=v=>v.toString(2).replace(/0/g,"").length;
if(R.length!==69||R.filter(r=>!r[1]).length!==2)throw Error("census");
for(const [,k,p] of R)if(k){
 const a=src(p);
 const code=bank.reduce((s,[i,c])=>a[i]!==x[i]&&a[i]!==y[i]?s^c:s,0);
 if(k+pop8(code)<7)throw Error("distance");
}
const expected=["8,12","12,16","8,12,16","42","8,12,42","12,16,42","8,12,16,42"];
for(let m=1;m<8;m++){
 const a=O.slice();
 if(m&1)a[12]=58;
 if(m&2)[a[16],a[17],a[18]]=[82,88,96];
 if(m&4)a[46]=288;
 const v=D(D(D(D(a).map(x=>x/2))));
 const read=v.flatMap((x,i)=>x===W[i]?[]:[i]);
 if(String(read)!==expected[m-1]||!R.some(r=>String(r[2])===String(a)))throw Error(m);
}
```

This separates the full-register sensor ceiling from the report ceiling: pooling can handle three wrong reports even though no use of the unpooled physical register can be robust to three. The wheel tapes remain congruence candidates only.
