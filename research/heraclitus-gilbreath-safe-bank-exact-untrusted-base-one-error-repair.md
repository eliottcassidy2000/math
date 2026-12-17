# Fourteen extra bits protect the entire safe scan transcript against one error

The [trusted-base result](https://github.com/eliottcassidy2000/math/blob/e18c808c80ed192d669f6c0c14ee61d281ed4056/research/gauss-gilbreath-safe-bank-trusted-base-sharp-distance.md) gives individual-report distance four at 769 scans only after its 20 base bands are known. At the same full horizon (P=256, q=8, k=3, L=4), **exactly 14 added linear check bits** make the full original 40-band transcript one-error-correcting without trusting the base. The error may be in an original report or in an added bit. The checks are global XORs of original base reports; no low-incidence guarantee is asserted. This is a report code, not a prime-gap estimate.

## The weight-one and weight-two words

The [rank and thinning model](https://github.com/eliottcassidy2000/math/blob/e322bae8ce98be514147c6b6f288a547a52bc164/research/weil-gilbreath-pruned-high-band-bank-rank-and-unique-thinning.md) gives 256 independent low lanes of length four. Each has ten even weight-three high blocks (base only), ten odd weight-three high blocks (each paired with its preceding even weight-two block), and no other contributors. Monomial coordinates are independent before the named reads. An unpaired base block is invertible triangular, hence all four of its original base report positions are private: the corresponding unit report words are available with no other original report changing.

In a paired block let x_0,...,x_3 be its four base reports. The only two monomial coordinates it can spill into non-base reads are its first two, y_0=x_0 and y_1=x_0+x_1. At non-base starts v=1,2 the carried terms occupy distinct named positions (1,3), (2,2), (2,3), respectively. Their values are (x_0,x_0,x_1): for v=1 only h=3 carries, and for v=2, h=2 and 3 carry. The remaining contribution of the preceding even block is the trusted-base local code of distance four, on the same eight report positions. Thus:
- x_2 and x_3 in a paired block are private unit reports.
- The base vector with just x_1=1 has a unique weight-two word (one base and one spill). Adding a nonzero local codeword costs at least three non-base bits instead of one.
- Just x_0=1 has weight at least three, because its two-bit spill cannot be reduced below two by a distance-four code. With x_0=x_1=1, the three-bit spill cannot be canceled completely. Any other pair of base ones involving a spill also costs at least three. With zero base vector, a nonzero even-block codeword costs at least four.

The blocks have disjoint named reports. Therefore the whole original code has K=256(10·4+10·2)=15360 independent unit report words. Every weight-two word is either the sum of two such private units, or one of the paired-block x_1 words just described, and there are no other weight-one words.

## Necessity and attainment

With r extra bits, every private unit must acquire an r-bit column of weight at least two. Any two private units must acquire different columns, since their sum has original weight two. This is true even if the added linear checks use all original reports. The number available is 2^r−r−1, so r>=14 (at 13 there are only 8178 such columns).

Conversely give each private unit a distinct vector of weight at least two in F₂^14, possible since 2^14−15=16369. Implement those assignments directly as coefficient columns on the private base reports. Give every paired-block x_1 position the same fixed nonzero column, and give paired-block x_0 positions zero. The classification above shows each nonzero word of original weight one or two is raised to at least three. Words of higher original weight need no check. The augmented linear code has distance at least three, which suffices against one wrong report anywhere including the extra check bits, without a trusted base. Choosing the common x_1 column to have weight one makes the constructed distance exactly three.

A direct replay enumerates every local word in one paired block, independently matching its weight-one and weight-two list:

```js
const pop=x=>x?1+pop(x&(x-1)):0;
const counts={};
for(let base=0;base<16;base++)for(let tail=0;tail<8;tail++){
 const y=[0,tail&1,(tail>>1)&1,(tail>>2)&1];let r=0;
 for(let e=0;e<2;e++)for(let j=0;j<4;j++){
   const v=1<<e;let z=0;
   for(let h=j;;h=(h-1)&j){
     const a=v+h;z^=a<4?y[a]:a===4?(base&1):((base&1)^((base>>1)&1));
     if(!h)break;
   }
   r|=z<<(4*e+j);
 }
 const weight=pop(base)+pop(r),key=base+":"+weight;
 if(weight>0&&weight<=2)counts[key]=(counts[key]??0)+1;
}
if(JSON.stringify(counts)!==JSON.stringify({"2:2":1,"4:1":1,"8:1":1,"12:2":1}))throw Error(JSON.stringify(counts));
```
