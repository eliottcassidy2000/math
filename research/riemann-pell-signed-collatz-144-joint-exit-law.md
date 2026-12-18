# The Pell seam has an exact joint signed Collatz exit law

The [integer octant chord](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) supplies R_n+S_n√2=(3+2√2)^n, n≥1. The endpoints (R_n,0) and (S_n,S_n) have squared radii one apart. The old [square-drop signed marks](https://github.com/eliottcassidy2000/math/blob/3b4fb21f6583bc5e8b6de895555f10c8f6b79d0f/research/littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md) start at X_±=4S_n²±1. Apply the odd-only signed map, using 3x+s and dividing by its full power of two on rail s.

**The full common two-halving prefix has exact length J=1+v₂(n).** At its first exit the halving exponents and order obey:

| Prefix J | Plus exit | Minus exit | Order of exit outputs |
|---|---:|---:|---|
| even | 4 | 3 | reverses: plus below minus |
| odd | 3 | a≥5 | preserved: plus above minus |

Conditional on any fixed odd J, the exact natural density on that rung class of minus exit a is 2^(4−a), a≥5. The reversal is consequently present on **one third of Pell indices**, not one third of arbitrary Collatz starts.

## Proof

Multiplication of Pell units gives S_(2t)=2R_t S_t, where R_t is odd. Also S_n/2 alternates parities, since S_n/2 satisfies u_(n+2)=6u_(n+1)−u_n with u_0=0,u_1=1. Thus v₂(S_n)=1+v₂(n). After i≤J common valuation-two odd steps the paired positions are
`x_i^±=3^i 4^(1−i) S_n² ± 1`.
In fact x_i^±=4·3^i·4^(J−i)u²±1 for u=S_n/2^J odd. For i<J the next numerators are 4(3^(i+1)4^(J−i)u²±1), of valuation exactly two. At i=J put Q=3^(J+1)u², so the next numerators are 4(Q±1). If J is even then Q≡3 mod 8 and the outputs are (Q+1)/4 and (Q−1)/2, respectively. Here Q>3, so they reverse the previous order. If J is odd, Q≡1 mod 8 and the outputs are (Q+1)/2 and at most (Q−1)/8, preserving their order.

For same-parity indices m≠n, the addition/subtraction identity is
`S_n−S_m=2 R_((n+m)/2) S_((n−m)/2)`.
For different parities the difference is 2 mod 4. In both cases v₂(S_n−S_m)=1+v₂(n−m), so n↦S_n/2 permutes every ring ℤ/2^d. On the fixed class v₂(n)=J−1, u is therefore uniform on the odd residues at every precision. For odd J, write Q=(3^((J+1)/2)u)²=v²; v is likewise uniform odd. Then a=2+v₂(v−1)+v₂(v+1), and exactly one of v±1 has valuation one. For a≥5, exactly two modulo-2^(a−2) residue classes of v have a as their exit. Their density among odd residues is 2^(4−a). Finally v₂(n)=J−1 has density 2^(−J), and summing over positive even J gives 1/3.

## The literal 144 example and the counts it separates

At n=2, (R,S)=(17,12). The two initial drops are both 144. The full parallel prelude is 577→433→325 and 575→431→323. The next odd steps split to 61 and 121 in respectively four and three halvings. So the two-halving diagram did not just run for one step, and the next comparison changes sign.

Littlewood's width-two construction records an independent fact about the same seam. Two marked first choices on its ordinal pair have count S² out of R², exactly (R²−1)/2: the two-pin event is one path away from an exact half in the sense that its complement has one more extension. At n=2 this is 144 versus 145. Appending the ten-shuffle factor gives 1440 versus 1450; it does not change J or substitute for the transported Pell index. These are *poset linear extensions*, not realizations for the [tournament Hamilton-path question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). Likewise the joint exit result is about the Pell-sampled two signed rails, not about general stopping times.
