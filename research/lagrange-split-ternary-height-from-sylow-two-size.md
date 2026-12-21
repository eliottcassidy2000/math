# The Sylow 2-order alone remembers the split ternary seed height

For the p=3,e=1 split rotating family, even the 2-part of the complete terminal group's order is strictly increasing with the seed height T. Thus no odd-order information, named characters, or composition-factor recognition is required to decode T. This is a refinement of [Shannon's full order decoder and terminal factor table](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md).

Let F_b be the completed rectangle with axes b+1,b, W_b its two-copy swap, S_b the completed square, and J the fixed companion. Write v(G)=v₂(|G|). Since v(GL_b(2))=b(b−1)/2,
```
f_b = v(F_b) = 2b²+b,
w_b = v(W_b) = 2f_b+1,
s_b = v(S_b) = 2b²−b+1 (b≥4),   s_3=18.
```
The exceptional s_3 uses the rank-four cocycle module tensored with the rank-three source, without the axis flip: 12+2·3=18.

For T≥2 write T−2=6q+j, b=3+q, 0≤j<6. The exact valuation, after subtracting v(J), is
```
2q³+(33q²+91q)/2 + residue,
residue = [f_b, f_b+s_b, w_b, w_b+s_b, w_b+f_b, w_b+f_b+s_(b+1)][j].
```
At T=1 it is s₃. The background sum comes from w_k+f_k=6k²+3k+1 over k=3,…,q+2. Thus the 2-adic storage size is T³/108+O(T²), compared to the full log₂ size T³/72+O(T²).

To prove strict monotonicity compare the six residues in order. The needed inequalities are 0<s_b<f_b and w_b=2f_b+1, all valid including b=3. At the band boundary the full W_b×F_b is now part of the background: the only comparison left is s_(b+1)<f_(b+1). The initial T=1→2 comparison uses s₃<f₃. This also yields a short decoder: find the unique band whose first valuation is below the input and whose next first valuation is larger; then compare the six exact residues.

For the timing collision heights 6k+3 and 6k+4, k≥1, the first complete rung agrees but their valuations differ by w_b−f_b−s_b=2b, with b=k+3. Thus just the Sylow 2-order separates the collision by the factor 2^(2b). This numerical readout is weaker than recovering the entire terminal group, yet it retains the whole seed height.
