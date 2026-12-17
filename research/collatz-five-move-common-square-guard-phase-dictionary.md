# The common-suffix dyadic guard is a five-move dictionary

The [landing-4/5 seam](https://github.com/eliottcassidy2000/math/blob/30c0aca79231b55accff9c80e1470c558ee0a6e2/research/collatz-common-suffix-two-landing-five-bit-seam.md) actually needs only **five** common terminal moves for both necessity and sufficiency of the two dyadic guards. Higher incoming carry cannot undo the square tests once the paired mod-8 conditions fix their valuations at 0 and 2.

More generally use the standard affine ascent coordinates with offset d determined by landing phase:
`T^(3q+r)(x)=3^(2q+r)(x+5)/2^(3q+r)−d_r` for the repeated-110 part, where (d₀,d₁,d₂)=(5,7,10). The expression tested by the [marked scanner dyadic guard](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md), after multiplying by the inverse odd denominator, is
`z = y−d_r+2^t U`,
where y is the normalized inverse carry and U is 2-adically integral. Here t=3k−j, and the guard tests z modulo 2^(t+3). Take t≥5 on both legs. For the original landings 4 and 5, every marked rung k≥7 already satisfies this. The two inverse words may have different prefixes and may even land on different rungs; only their last five moves are held equal.

| Offsets on the two legs | Common carry mod 32 | Last five moves |
|---|---:|---|
| 7,10 | 11 | 01011 |
| 5,10 | 14 | 01110 |
| 5,7 | None | None |

Hence three different landing phases cannot share a five-move ending and all pass these guards in the stated range. The phase-0 row is an identity for the dyadic affine guard if it is imposed at those landings; it does not open a fresh-join branch that the existing scanner omitted.

**Proof.** The normalized update is `y↦2y` or `y↦(2y−1)/3`, so a common five-move suffix makes both carries identical modulo 32, not necessarily beyond. For offsets 5 and 7 no two squares modulo 8 differ by 2. For offsets 7 and 10 their ordered difference is 3 and the only pair modulo 8 is (4,1). For offsets 5 and 10 their ordered difference is 5 and the only pair is (1,4). A value 1 mod 8 is already an odd square in Z₂; a value 4 mod 8 has valuation two and is a square precisely if it is 4 mod 32. Both statements about square residues remain exact at every precision at least five. This establishes each row without dropping any higher input bit that affects the verdict. The [normalized carry decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md) reads the last bit from parity and inverts its branch, producing the two endings. For any length-s common suffix library with s≥5, the count is 2^(s−5), or binomial(s−5,h−3) at prescribed odd count h, for either compatible pair. Integral legality, freshness, smaller-source height, and common Pell marks remain separate.

```js
const sq=new Set([0,1,4,9,16,17,25]);
const decode=y=>{
 let w="";
 for(let r=5;r;r--){
  const b=y&1;w=b+w;
  y=(b?(3*y+1)>>1:y>>1)&((1<<(r-1))-1);
 }
 return w;
};
const actual=[];
for(const [d,e] of [[7,10],[5,10],[5,7]]){
 // Necessity mod 32; sufficiency uses the two actual valuation classes.
 const Y=Array.from({length:32},(_,y)=>y).filter(y=>sq.has((y-d)&31)&&sq.has((y-e)&31));
 actual.push(Y.map(y=>[y,decode(y)]));
}
if(JSON.stringify(actual)!=='[[[11,"01011"]],[[14,"01110"]],[]]')throw Error("phase table");
```
