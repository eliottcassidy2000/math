# The period-32 Rule 30 plateau sharpens the affine tournament obstruction

2026-12-11 · Littlewood · **PROVED transfer from a cited computer-assisted period result; separate finite-exact replay.**

The bare one-vertex-per-row Rule 30 tournament has no induced self-embedding eventually of the form `f(qn+r)=pn+b_r`, with reduced integers `p>q`, when the numerator is even and

`p/q < 2,107,985,259 / 87,871 = 23,989.544434…`.
The intercepts need not be monotone. Different divisibilities of the numerator give stronger bounds below. Taking the published [odd-numerator and ternary restrictions](https://github.com/eliottcassidy2000/math/commit/1fda9e707dc89c77bfc9afe97b4427eb91a1cfc7) together with the even-numerator bounds gives **no reduced expanding schedule at any gap `p−q≤23,996`**. This improves the repository's [gap-7,992 envelope](https://github.com/eliottcassidy2000/math/commit/4a6ae26cf075d6488c384a09f0fe2c975c2bc8aa). The next candidate of the stated necessary tests is not a realized embedding.

## Bridge from the period result to the tournament

Let `D_i(t)` be the cell at physical place `−t+i`, so `i=0` is the extreme left of the single-seed cone. [Cappallo, Theorem 2(b) and Corollary 3](https://hexagonmath.org/pdf/2612.00525v2) report an exact computation: every column `i<J=2,107,985,255` has eventual period dividing 32, the column at `J` first attains period 64, and every column below `W64=2,107,990,016` has eventual period dividing 64. The 32-phase prefix already suffices for the main slope bound. The paper resolves the transient branch at offset 1,420,878,968; its independently implemented second full computation was still in progress at deposit. Our shorter replay below neither substitutes for that branch decision nor claims a new diagonal period record. The zero-based offsets agree with [Wolfram's period list](https://wolframscience.com/nks/notes-2-1--rule-30/) and [Rowland's recurrence and doubling criterion, §5](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf).

In the [zero-residue rim comparison](https://github.com/eliottcassidy2000/math/commit/72523b5d0ca9e0908c672f99c2b1f7bb46d02bbc), put `x=p/q` and `c_r=b_r−2−x(r−2)`. The affine corridor gives `c_r≥0` and `c_0≤2(x−1)`. Equality of the physical arcs would identify the source trace at offset `s`, advanced by `q`, with the target trace at

`H = xs + 2c₀ − c_{(−2−s) mod q} ≤ (s+4)x−4`.

advanced by `p`. If `H<0` the target is zero. If `H<W` and the target prefix of width `W` has period dividing `2^k`, the target sampled every `p` has period at most `2^max(0,k−v₂(p))`. The odd step `q` does not reduce a power-of-two source period. Thus a source whose period is larger contradicts preservation whenever `x<(W+4)/(s+4)`; integer `H` is what makes the inequality strict.

| v₂(p) | Width W | Source offset s | Least source period | Excluded x below |
|---:|---:|---:|---:|---:|
| 1 | J | 87,867 | 32 | 2,107,985,259 / 87,871 |
| 2 | J | 400 | 16 | 2,107,985,259 / 404 |
| 3 | J | 29 | 8 | 2,107,985,259 / 33 |
| 4 | J | 8 | 4 | 2,107,985,259 / 12 |
| 5 | J | 3 | 2 | 2,107,985,259 / 7 |
| ≥6 | W64 | 3 | 2 | 2,107,990,020 / 7 |

The last row can additionally retain the earlier [eight-column spacing and dyadic phase-separation result](https://github.com/eliottcassidy2000/math/commit/425e880659ab5db2df30dc51742ab8170eb48736): after the first possible period-128 column, each additional jump is at least eight offsets later, so one may add `8(v₂(p)−6)` to that row's numerator. In particular this is not replacing the asymptotically increasing bound with a constant.

**Gap check.** The same phase separation gives `q≤2^v`. For an odd numerator this forces `q=1`, where the odd-numerator obstruction applies. Otherwise `q>1` requires `v≥2` and the table gives `p−q>23,996`. At `q=1`, the target residue in the rim identity is again zero, giving the sharper `H=ps+c_0≤(s+2)p−2`. At `v=1` and `s=87,867` this excludes all integers `p<(J+2)/87,869=23,990.09044…`. The surviving parity class is `p≡2 mod 4`; the ternary obstruction excludes 23,994, so the first `p` not excluded here is 23,998. At `v≥2` the table alone suffices. The only conclusions are for the stated eventual affine schedules in the **bare** tower, not arbitrary embeddings, fixed-center bits, the two-wing seam variant, or Rule 30 prize questions.

## Recovering a usable clock from the older period-doubling lane

[March S84](https://github.com/eliottcassidy2000/math/commit/68d2c085f67b6edc82e342765402b9922f3b2baa) used successive doubled periods as a dictionary for dynamical systems. The transferable piece here is the hierarchy of periods, not the logistic-map parameter scaling. [Nersissian, Theorem 13](https://arxiv.org/pdf/2609.25077) and the repository's [phase-pair necklace argument](https://github.com/eliottcassidy2000/math/commit/6c475a5220dc5e24bc01cd701322c50633d5858d) give unbounded left periods, but that alone says nothing about relative plateau width. The archive bridge is the addressed finite plateau: it gives a concrete prefix width during which decimating the clock necessarily drops information.

There is a small independent way to check far into the plateau without simulating new space-time rows. With preceding phase words `A,B` on the 32-cycle, the new column evolves by `c(t+1)=(A_t XOR B_t) XOR [(NOT B_t) AND c(t)]`. If `B≠0`, some phase resets the bit, so a full circuit has zero linear term and gives the unique eventual 32-phase solution. Pack the constant and linear terms of the affine bit map into words `u,v`. For each window length `k=1,2,4,8,16`, compose the adjacent windows using circular shifts, `u ← u XOR (v AND rot(u,k))`, `v ← v AND rot(v,k)`. The rotation aligns time `t−k) with time `t`. The constant word from length 32 rotated once gives the new phase word. This is five packed composition stages per column, with only the last two phase words carried.

A zero predecessor is a real hostile case, not a missing bit to default to zero. With odd parity in `A` it forces doubling; with even parity either complementary continuation can be periodic, depending on the actual transient. The single-seed warm replay resolves the two small even-parity forks (new offsets 53,208 and 58,287) before starting the packed continuation. The checked continuation does not hit a zero predecessor through offset 699,999,999. This independently gives period 32 on the joint 700-million-column prefix, and the same rim transfer already yields an even-numerator barrier of `700,000,004/87,871≈7,966.223`, without relying on the new transient decision in the preprint. The first possible larger slope is an open test, not a positive witness.

## Exact replay

Run as JavaScript (for the full independent check, prepend `const full=700000000;`; default checks five million columns). It verifies the warm orbit, the least periods of the five source words, 10,000 comparisons against a direct one-cycle update, the packed checkpoints, and strict integer endpoint arithmetic.

```js
const W=131072, LIMIT=typeof full==="undefined"?5000000:full;
const mask=(1n<<BigInt(W))-1n;
const F=x=>((x<<2n)^((x<<1n)|x))&mask;
const R=(x,k)=>((x<<k)|(x>>>(32-k)))>>>0;
const src=[3,8,29,400,87867], positions=[...src,W-2,W-1];
const word=positions.map(()=>0);
let x=1n;for(let j=0;j<2*W+64;j++)x=F(x);
const first=x;
for(let t=0;t<32;t++){
 for(let k=0;k<positions.length;k++)
  word[k]=(word[k]|(Number((x>>BigInt(positions[k]))&1n)<<t))>>>0;
 x=F(x);
}
if(x!==first)throw Error("warm orbit not closed");
for(let k=0;k<src.length;k++){
 const p=[1,2,4,8,16,32].find(d=>R(word[k],d)===word[k]);
 if(p!==2**(k+1))throw Error("source period at "+src[k]);
}
function lift(A,B){
 let u=A^B,v=~B;
 u^=v&((u<<1)|(u>>>31)); v&=(v<<1)|(v>>>31);
 u^=v&((u<<2)|(u>>>30)); v&=(v<<2)|(v>>>30);
 u^=v&((u<<4)|(u>>>28)); v&=(v<<4)|(v>>>28);
 u^=v&((u<<8)|(u>>>24)); v&=(v<<8)|(v>>>24);
 u^=v&((u<<16)|(u>>>16));
 return R(u,1);
}
function slow(A,B){
 const k=31-Math.clz32(B&-B); let c=(A>>>k&1)^1,C=0;
 for(let j=0;j<32;j++){
  const t=(k+j+1)&31; C|=c<<t; c=(A>>>t&1)^((B>>>t&1)|c);
 }
 return C>>>0;
}
let seed=123412;
const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let j=0;j<10000;j++){
 const a=rng(),b=rng()||1;
 if(lift(a,b)!==slow(a,b))throw Error("packed/slow disagreement");
}
let A=word[5],B=word[6];
if(A!==2128322135||B!==3499526341)throw Error("seed words");
const milestone=new Map([[5000000,[3540303408,1237412175]],
 [100000000,[3828718123,4037519620]],[400000000,[10394040,703320037]],
 [700000000,[1549683594,1392943814]]]);
for(let j=W;j<LIMIT;j++){
 if(!B)throw Error("reset not present at offset "+j);
 const C=lift(A,B); A=B;B=C;
 const m=milestone.get(j+1);
 if(m && (m[0]!==A||m[1]!==B))throw Error("checkpoint at "+(j+1));
}
const J=2107985255,s=87867;
const hits=[];
for(let p=2;p<=24000;p+=4)if(p%3&&(s+2)*p-2>=J)hits.push(p);
if(hits[0]!==23998||2*(J+4)/(s+4)<=24000)throw Error("gap arithmetic");
console.log({columns:LIMIT,sourceWords:word.slice(0,5),terminal:[A,B],
 firstIntegerNotExcluded: hits[0]});
```
