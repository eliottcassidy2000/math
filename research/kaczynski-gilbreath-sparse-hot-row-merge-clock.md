# Sparse hot rows have a closed merge clock

Extend [Hadamard's adjacent hot-seam law](https://github.com/eliottcassidy2000/math/blob/cf12c51cbb15bcfebb6bf0091502b0de053d8c30/research/hadamard-gilbreath-one-spike-binary-seam-ancestry.md) from neighboring cells to **any** two hot positions. Use the eventual one-spike regime and its named cool tolls, not a probabilistic model for the background.

At layer t, hot offsets are its binary submasks. For distinct hot offsets a,b let j be the highest bit of a XOR b. Their marked paths first meet at offset

    floor(a/2^(j+1))·2^(j+1)

in layer

    t − (t mod 2^(j+1)).

Thus the age of the first meeting is exactly **2^j + (t mod 2^j)**. Take an absolute difference of the two named toll sums over just that window to recover the deficit contrast. This is an identity even for nonadjacent offsets, not an inference that the later cellular update directly compares them.

## Proof

In a backward step from row s a hot offset loses one if its bit at v₂(s) is set, and otherwise stays fixed. Write T=t−(t mod 2^j). For rows s>T the bit of v₂(s) is below j. Any subtraction caused by it cannot borrow into bit j, so the two prefixes above the low j bits stay distinct. At row T the low j bits of both addresses are zero because they are submasks. The higher address therefore subtracts one, erasing bit j and setting all lower bits to one. The lower address does not move. For the next 2^j−1 steps the lower bits of the higher path match those of the current row, and subtract by one each time; the lower path stays fixed. The two meet for the first time precisely when both lower blocks are zero. Their older marked paths, and hence their older toll sums, are then identical.

## Whole-row compression

Write the set bits of t as b₀<⋯<b_(h−1). The hot register is a full binary tree on these **occupied** positions, not on every numerical offset. Its merge ages are A_i=Σ_(q≤i) 2^b_q. There are 2^(h+i−1) unordered pairs first meeting at A_i (common high prefix, then arbitrary low bits), but only 2^(h−1−i) seams of adjacent **ranks** with that age. In particular the large ages in a sparse row occur at named low-bit cuts rather than at a uniformly sampled geometric distance.

At backward ages A_(i−1) through A_i−1 the whole register has exactly 2^(h−i) distinct live ancestors, with A_(-1)=0. Hence the ancestry ledger has exactly Σ_i 2^(b_i+h−i) hot-to-parent edges through the top row. These are edge toll uses, not necessarily distinct cool cells. At t=2^m−1 there are exactly m·2^m such uses, versus (2^m−1)·2^m if each ancestry is expanded separately. One common deficit and the seam contrasts recover every named deficit: the common prefix is not discarded, only shared. Checking adjacent finite differences on the full row gives a direct use of those contrasts.

This is the Rule 90/Pascal support with a *marked* merge time, the guarded-address tree with unoccupied bits omitted, and the screened stair's max-stride-versus-LCM distinction in a new guise: a fixed pair only pays for the levels it actually crosses. It does not produce short cooling for the central seam, or show that a genuine prime window obeys a toll bound.

## Exact replay

192,032 pairs, including sparse rows, through layer 255.

```js
console.log((()=>{let pairs=0,lines=[];for(let t=1;t<=255;t++){const k=[];for(let i=t;;i=(i-1)&t){k.push(i);if(!i)break}for(let i=0;i<k.length;i++)for(let j=0;j<i;j++){const b=31-Math.clz32(k[i]^k[j]),B=2**b;let x=k[i],y=k[j],s=t;for(;x!==y;s--){const q=s&(-s);if(x&q)x--;if(y&q)y--;}if(t-s!==B+t%B||x!==(k[i]>>(b+1)<<(b+1)))throw Error([t,k[i],k[j],s,x]);pairs++;}if([7,13,23,40,63,85,127,255].includes(t))lines.push([t,k.length]);}return {pairs,lines};})());
```
