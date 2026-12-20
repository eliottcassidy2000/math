# One padded triangle count encodes both trace and root number

Use [the two-shore energy construction](https://github.com/eliottcassidy2000/math/blob/fbb913b5ce134ed24904d864e46c1911c86c30ee/research/gauss-elliptic-two-triangle-counts-no-root.md), where the directed triangle count reads the square of the sum of a sign word over an odd finite field. One can eliminate the auxiliary root number and the second count by using a larger field and a marked padding register. The price here is quadratic size, not a more efficient invariant at the original size.

Let E:y²=f(x) be the elliptic model over F_q of odd characteristic. Put a=−Σ_x χ(f(x)), and let r be its number of roots. Use two regular shores over an extension field, so the sign word has length Q. Choose an extension field of cardinality Q at least 14q+1 (for q≥17, q² already works; otherwise choose a higher odd power of q). For each x∈F_q allocate seven sign slots with net sum 5, −5, or 1 according as χ(f(x)) is +1, −1, or 0 and set every remaining slot positive. The total sign is
    
    S=Q−7q−5a+r>0,

because |a|≤q by the elementary character sum bound. The triangle count gives S by the positive square root after subtracting the field-size constant. Then S−(Q−7q)=−5a+r, and r∈{0,1,3} is its least nonnegative residue modulo 5. Thus both r and a follow from one actual directed-triangle count. No named input root or extra marked flip is necessary; only the known padding and field-size constants are used. The arbitrary slot labels may be fixed in advance and all shores have odd cardinality. This is a local encoding, not a rational-rank inference.

This distinguishes the number of counts from the number of vertices: Gauss's two-count read is linear in q, whereas the padded single count may be much larger.
