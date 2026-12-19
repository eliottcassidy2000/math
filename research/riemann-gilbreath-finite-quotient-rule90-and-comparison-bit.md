# The only nonconstant finite scalar quotient of Gilbreath's local rule

Let Δ(a,b)=|a−b| on nonnegative integers. A scalar observation c is an exact deterministic local quotient if the color of Δ is determined by the two input colors for every input pair. This covers all finite alphabets, not just residues. The only nonconstant one is parity, up to renaming. On a staggered lattice its elementary cellular automaton is [Wolfram's Rule 90](https://wolframscience.com/nks/notes-2-1--cellular-automaton-rules-as-formulas/), or Rule 165 after swapping the two colors. Of the 256 binary radius-one tables, these are the only nonconstant scalar quotients in this alignment. The old center is irrelevant, because the two staggered input cells determine the next cell independently of it. This is not a classification of block encodings or of prime-specific restrictions.

Proof: any collision c(a)=c(b) with a<b implies c(0)=c(b−a) by comparing both with a. Therefore any positive collision distance d gives period d: compare 0 and d against x+d to obtain c(x+d)=c(x). Take the least positive collision distance (a finite color range ensures one). Its period and its minimality say exactly that the color classes are the residues mod d. Then compare 0 and d against 1 (if d≥2): distances 1 and d−1 must have the same residue, so d divides 2. The proof also works on every initial interval [0,H] with H≥1 if there is any collision: the period argument applies whenever x+d≤H; otherwise an injective alphabet is possible. Thus on finite caps the only noninjective congruences are the constant and parity ones.

## Exactly when one more bit is necessary

At width 2^h, the two residues determine d=(a−b) mod 2^h, and the only possible folded outputs are d and −d. They are equal exactly if d is 0 or 2^(h−1); otherwise either comparison order can occur with those same residues by adding 2^h to either nonnegative input. A single comparison bit, whether a<b, is therefore sufficient, and at precisely the other differences it is necessary in an unrestricted scalar local model. Over mod four it is needed only at mixed parity.

In particular let a₀,b₀ be the low bits and a₁,b₁ the next bits. The two output bits are
```
low  = a₀ xor b₀
high = a₁ xor b₁ xor ((1−a₀)b₀) xor ((a₀ xor b₀)·[a<b]).
```
The third term is the ordinary subtraction borrow. Negating an odd residue mod four flips its high bit; negating an even residue does not. This explains precisely what parity loses at the prime-frontier wall: the first extra bit cannot be computed from input colors alone, and the necessary comparison is gated by the existing Rule 90 bit. It does not assert statistical control over comparisons along the actual prime frontier. See the [genuine-prime exit clock](https://github.com/eliottcassidy2000/abstract-structures/blob/e4ba7f52385b22e892be6cf6fe55a548c6ffbb80/abstract-concepts/gilbreath-genuine-prime-exit-dyadic-rule90-clock.md) for the parity projection that motivated the question.
