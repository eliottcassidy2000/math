# Exact fixed parity budgets for up to three tournament-shuffle lies

For each of the two [Golay shuffle fibers](https://github.com/eliottcassidy2000/math/blob/0c2449f4fdfbddac670797a68c90d557e3fbe5c5/research/tournament_shuffle_boundary_golay_exact_parity_reads_20261215.md), with chains of sizes 3+20 or 3+21, the exact fixed lengths for linear encoders of the Golay remainder are

    distance:  1   2   3   4   5   6   7   8
    length:   11  12  15  16  20  21  22  23

These are XORs of cross arcs. Three lies cost exactly 22 even with unrestricted fixed binary reports, or 23 with one known erasure. Two lies cost exactly 20 in this concatenated class and 19–20 in the unrestricted class. For t lies and e erasures use distance 2t+e+1. The errors are in reported answers, not in a shared upstream cross-arc matrix.

**Construction.** The shuffle boundary is the affine sum of adjacent two-position toggles from its arc array. The 11-bit Golay remainder is injective on its weight-three boundary words. Concatenate this inner map with any linear 11-bit encoder; every coordinate remains an arc XOR with a standard known offset. At distances 1–4 use the uncoded, parity, Hamming and extended Hamming maps from the previous result. At 5 use the shortened Wagner code [20,11,5], citing the [stored construction](https://www.codetables.de/BKLC/BKLC.php?q=2&n=20&k=11). A basis in hexadecimal is verified below. Extend parity for distance 6. For 7 and 8 use the 11 shifted copies of (1+z)g(z) on 23 positions, with one puncture for 7. These 23-bit codewords belong to the even subcode of the cyclic Golay code and hence have distance 8. Thus the code used to label the shuffle and the code used to protect its answers can both be built from the same Golay polynomial for the three-lie case, but play different roles.

**Converse.** The code has 1,771 or 2,024 distinct labels regardless of implementation. At 19 reports, distance five would extend by parity to a length-20 distance-six code. Table I of [Best, Brouwer, MacWilliams, Odlyzko and Sloane](https://neilsloane.com/doc/Me54.pdf#page=1) only gave the upper bound 2,372 there, not sufficient. The quadruple-distance bound of [Gijswijt, Mittelmann and Schrijver](https://arxiv.org/abs/1005.4959) gives 2,279, still not sufficient. So there is no unconditional lower bound of 20 from that line of reasoning. At 21 reports and distance seven, extension gives length 22 and distance eight, at most 1,024 labels by Best et al. In this case the fixed minimum is exactly 22. Puncturing one query proves the 23 lower bound for distance eight. At 18 reports and distance five, parity instead gives length 19 and distance six; the bound 1,237 is sufficient. Thus for arbitrary reports the distance-five optimum is 19 or 20, and by puncturing the distance-six optimum is 20 or 21.

**An exact 20/21 for encoders of the Golay remainder.** The legal inner label set S has size >2^10 in F₂^11. Hence S+S is the entire label space, since S intersects every translate of itself. Consequently every nonzero input of any linear outer encoder occurs as a difference of two valid shuffle labels. No benefit comes from the missing syndromes. A distance-five concatenation with 19 answers would give a binary linear [19,11,5], ruled out by the [linear-code bound](https://www.codetables.de/BKLC/BKLC.php?k=11&n=19&q=2). Puncturing treats distance six. This applies to any fixed parity list factoring through the given remainder, not all possible arc parity lists. In particular the known numerical bracket and the exact concatenated answer are different statements.

**Archive connections.** [Golay centroid cards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) distinguish the support label from its compressed centroid. [Gilbreath span-498 readouts](https://github.com/eliottcassidy2000/math/blob/c334443deaec740bfb1163ad0d2a8de043e3cd0f/research/gilbreath-span-498-joint-one-lie-and-gateway-outages.md) similarly separate report corruption from changing the actual input. [Project 11 marked outputs](https://github.com/eliottcassidy2000/math/blob/173d207d7c63df7c51f7e7edd5ad3adb57321694/research/project11-short-optimal-marked-checks-on-output-socles.md) use an admissible menu: arbitrary compositions here are legal because every remainder bit is a cross-arc XOR; an analogous claim in a supplied source frame needs its own menu check.

## Replay

```javascript
const wt=x=>x.toString(2).split("1").length-1;
const g=[11,9,7,6,5,1,0].reduce((s,j)=>s^(1<<j),0);
const remainder=x=>{for(let j=22;j>=11;j--)if((x>>j)&1)x^=g<<(j-11);return x;};
const W=[0xf0003, 0x8901c, 0x58021, 0x38045, 0xa108d, 0x5010d, 0xf020c, 0x6140c, 0xb9800, 0x2b004, 0x5d004];
const G=Array.from({length:11},(_,j)=>(g^(g<<1))<<j);
const checks=[[W,20,5],[W.map(x=>x|((wt(x)&1)<<20)),21,6],
 [G.map(x=>x&((1<<22)-1)),22,7],[G,23,8]];
for(const [rows,n,d] of checks){
  const code=[0]; for(const r of rows)code.push(...code.map(x=>x^r));
  if(new Set(code).size!==2048||Math.min(...code.slice(1).map(wt))!==d)throw Error(n);
}
for(const n of [23,24]){
 const labels=new Set();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const s=remainder(((1<<i)|(1<<j)|(1<<k))&((1<<23)-1));
  if(labels.has(s))throw Error("inner collision"); labels.add(s);
 }
 console.log(n,labels.size);
}
```
