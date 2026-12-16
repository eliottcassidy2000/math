# Every perfect-length Hamming interval has a genuine two-word hole

The [pooled cycle interval theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/35b6eae5af858af1722ef01ccd2d1a680d8509ea/concepts/cut-codes/moore-cycle-hamming-length-intervals.md) left a two-word gap. [Euler closed C14 by exact enumeration](https://github.com/eliottcassidy2000/abstract-structures/blob/ce8b1852f5d582c3832fe08c87449932057f2929/concepts/cut-codes/moore-fourteen-cycle-pooled-eight-sharp.md). Here is a non-enumerative obstruction for every perfect length and an attaining construction for all of them.

Let r≥3, n=2^r−1 and K=2^n/(n+1). The cycle of length **K−2** needs exactly **n+1** distinct fixed pooled cut reads to distinguish no marks from two distinct marked edges with one wrong report. In particular the first cases are **14 edges, 8 reads** and **2046 edges, 16 reads**. This does not price raw Collatz products.

The equivalence: concatenate the cut-query answers to one marked edge as its signature. The family of edge signatures must have pairwise Hamming distance at least three, so that every two-mark answer word is at distance at least three from zero. Their XOR is zero because every cut meets the cycle evenly. Conversely any such signature family can be integrated by vertex prefix-XOR and does define cuts. A nonzero distinct coordinate form gives a nonempty distinct cut.

## Lower bound by counting holes one coordinate at a time

Assume a binary length-n code C of size K−2 and minimum distance ≥3 has XOR zero. The radius-one balls are disjoint and their uncovered set has exactly 2(n+1) words. In any coordinate let c_0,c_1 count the codeword bits. Both are even (from XOR zero and even total), and c_0+c_1=K−2≡2 (mod 4), so c_0−c_1≡2 (mod 4).

A ball centered at bit zero has n zero bits and one one in that coordinate, and vice versa. Hence the difference of the numbers of uncovered zeros and ones is −(n−1)(c_0−c_1). Its absolute value is ≤2(n+1). Since n≥7, the only permitted differences of the code counts are ±2. Independently complement each coordinate so c_0>c_1. This preserves the zero XOR and leaves exactly **two uncovered words with zero** in each coordinate. There are at most 2n uncovered words with at least one zero, plus at most one all-one word. That's at most 2n+1 uncovered words, contradicting the required 2n+2. Fewer than n reads are also ruled out (pad with zero coordinates for the lower bound).

## Upper bound via one local splice, lifted to every length

Label coordinates by the nonzero elements of F₂^r. Let H be the standard Hamming kernel (syndrome is the XOR of active labels), and U the 3-space consisting of labels 0,…,7 in binary. H contains 16 words supported in U. Remove this entire block. Replace it by the following fourteen length-eight words, supported on coordinates 1,…,7 and one new bit, using ordinary bit numbering:
 
```
152 119 69 45 132 18 250 94 177 75 159 174 131 253
```

This local packet has XOR zero and minimum distance three. The new bit equals g(s)=1 for s=1,2,3 and 0 otherwise, where s in U is the XOR of its seven old active labels. That last property is what enables the splice.

For every retained word of H, let w be its outside-U part. Its outside syndrome s lies in U, and its inside part has syndrome s as well. Append the bit 1−g(s) if |w|=2, and append zero otherwise. No retained outside part has weight one (one outside label is not in U). For |w|≥3 the retained word is separated from every inserted word by its outside part alone. For |w|=2, different old inside parts already give distance three, and equal inside parts have equal syndrome and opposite new bits. Retained pairs had distance ≥3 before appending. The 16 removed words and the entire linear H each have XOR zero. For every fixed nonempty outside part, the compatible inside words form a coset of the size-16 inside Hamming code, so the new bit occurs an even number of times. Together with the local packet this proves global zero XOR.

At r=3 the eight distinct nonzero coordinate forms can be read directly from the packet. For r≥4, each old coordinate and each pairwise difference of old coordinates is nonzero on H: a zero-syndrome triple of labels can be chosen containing one indicated label while avoiding another. Thus at least K/2>16 words of H witness each old nonzero form and each old pair difference, so deleting the inside block cannot erase any distinction. The new bit is nonzero on the packet. To separate it from any old bit, take an outside part of weight four within a nonzero coset of U. Its syndrome is in U, and its appended bit is zero. If testing an outside coordinate, choose the four labels to include it. If testing an inside coordinate, choose one of the 16 inside completions with that bit one. This distinguishes every physical cut.

## Local certificate

```js
const W=[152,119,69,45,132,18,250,94,177,75,159,174,131,253];
const pop=x=>x.toString(2).replace(/0/g,"").length;
function syn(w){let s=0;for(let i=1;i<=7;i++)if(w>>(i-1)&1)s^=i;return s;}
const g=s=>+(s>=1&&s<=3);
if(W.reduce((a,b)=>a^b,0)!==0)throw Error("XOR");
for(let i=0;i<W.length;i++){
 if((W[i]>>7)!==g(syn(W[i])))throw Error("splice bit");
 for(let j=0;j<i;j++)if(pop(W[i]^W[j])<3)throw Error("distance");
}
const cols=Array.from({length:8},(_,i)=>W.map(x=>(x>>i)&1).join(""));
if(new Set(cols).size!==8||cols.includes("0".repeat(14)))throw Error("physical cut collision");
```

The extension is uniform at perfect lengths, not a claim about shortened lengths such as the 30-cycle at nine bits. The obstruction distinguishes a near-perfect packing from a closed edge-signature bank: packing density alone cannot see the last XOR. The construction keeps the global code and repairs just one three-dimensional syndrome block.
