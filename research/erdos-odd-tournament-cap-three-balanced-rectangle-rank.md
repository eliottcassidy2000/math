# At cap three an odd tournament chart loses exactly one possible bit

This continues [Hadamard's cap-two odd rectangle decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02e65b37e86164d22b27ef2fe3f5ae6bdc33521d/sources/hadamard-project-zeros-cap-two-tournament-rectangular-holonomy.md) and the [marked matrix-half atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md). It concerns ordinary integral lattices at 2, not a new scaling operation in the Lean formalization or a construction of an absolute shtuka.

Use the chart [I;X] with X an all-odd q×r block and a named pivot. Normalize its first row and first column to 1 using row and column units. This is unique on the block: every gauge preserving both marks acts trivially. Write each normalized entry modulo 8 as (-1)^s 5^t, with s,t in F₂. The first row and column of both arrays vanish. Put d=(q−1)(r−1), and suppose s is known from the cap-two readings.

**Result.** If s=0, exactly d additional double-exchange cap-three bits recover t. If s≠0, exactly d−1 bits recover t modulo the sole ambiguity t↦t+s. This ambiguity cannot be distinguished even by all clipped valuations of all maximal minors of [I;X], not only the doubles. It is genuine chart information: the two normalized blocks differ modulo eight, and normalization removes all row and column gauge freedom.

For a rectangle R, its two diagonal products differ by a unit times the cross-ratio minus one. If its s-parity is odd, the determinant has valuation one, and gives no t-bit. If its s-parity is even, then valuation is two or at least three according as its t-parity is odd or even. A cap-three corner, leaving the chosen r rows unshifted and shifting the others by three, therefore reads exactly this bit on balanced rectangles; every competing minor incurs at least three. The information is the linear map formed by all s-balanced rectangle parities.

To compute the kernel, let h be a hidden t-perturbation, normalized along the same first row and column. Compare row i with the first row. Any two columns with equal s in row i give an s-balanced rectangle. Thus h_i is constant on each sign class in s_i and vanishes on the zero class; write h_i=a_i s_i. Now compare two rows i,j. The same argument shows h_i+h_j belongs to the span of s_i+s_j, with zero coefficient vector required if s_i=s_j. For two distinct nonzero row vectors independence over F₂ forces a_i=a_j. For two equal nonzero row vectors the same equality follows because their h-difference is zero. All nonzero rows therefore use one common coefficient. Conversely h=s plainly vanishes on all s-balanced rectangles. This proves kernel span(s), including the zero case. A basis of the rectangle equations uses exactly their rank many reads, and fewer binary reads cannot distinguish the 2^rank outputs, even with feedback.

Every larger exchange minor is a determinant of a square submatrix of X of size h≥3. If an entry changes by a multiple of four, its cofactor is divisible by 2^(h−2): subtract the first row from every other row of that odd cofactor matrix. So changing high bits changes the determinant by a multiple of 2^h, invisible when clipped at three. A one-exchange minor is a unit. This verifies that no other clipped minor fills the lost bit. In coordinates the residual involution acts on units by u↦u·5^s(u), swapping 3 and 7 while fixing 1 and 5.

Minimal witness: on a 2×2 normalized block with interior entry 3 versus 7, the only double-exchange determinant has valuation one in both cases. On the flat s-chart with interior 1 versus 5, the same probe does distinguish the third digit. This is why the exact budget depends on the earlier sheet, rather than only on the block size.

## Exact rank replay

```js
for (let q=2;q<=4;q++) for (let r=2;r<=5;r++) {
  const d=(q-1)*(r-1), forms=[];
  const bit=(i,j)=>i&&j ? 1<<((i-1)*(r-1)+j-1) : 0;
  for(let i=0;i<q;i++)for(let h=i+1;h<q;h++)
    for(let j=0;j<r;j++)for(let l=j+1;l<r;l++)
      forms.push(bit(i,j)^bit(i,l)^bit(h,j)^bit(h,l));
  const parity=x=>{let n=0;while(x){x&=x-1;n^=1;}return n;};
  for(let s=0;s<(1<<d);s++){
    const rows=Array(d).fill(0);let rank=0;
    for(let w of forms)if(!parity(w&s)){
      while(w){
        const j=31-Math.clz32(w);
        if(rows[j])w^=rows[j];
        else{rows[j]=w;rank++;break;}
      }
    }
    if(rank!==d-Number(s!==0))throw Error({q,r,s,rank});
  }
}
```
