# Strict/weak Hamilton reciprocity: every nonvanishing factorial order is necessary

**PROVED** for arbitrary ternary comparisons, same tie pattern and one strict arc flip. The [strict/weak complement expansion](https://github.com/eliottcassidy2000/each-problem/commit/71a35722378763f9f5529b221459f89d5a06d549) gives, for a strict digraph D,
```
H_w = Σ_{r=1}^n (-1)^(n-r) r! L_r(D),
```
where L_r counts unordered covers by r nonempty directed paths (including singleton paths). This expansion follows by contracting the selected strict directed linear forest in the complement inclusion-exclusion identity. For a fixed modulus M the terms with M|r! vanish.

**The exact universal minimal cover bank is the set of r with M∤r!**, in the following precise sense: if n is allowed to vary, omitting any one such r while supplying all other cover counts and the literal tie graph cannot determine H_w mod M. There is an example with n=r+2 and one flipped strict edge. This is an individual-order obstruction, stronger than merely requiring the initial bank up to the last nonvanishing factorial.

## Construction

Start with vertices 0,1,2, tie 0 and 2, and use the two strict arcs 0→1,1→2 in A versus 0→1,2→1 in B. In A there is exactly one strict Hamilton path; in B none. Both have exactly two two-path covers (one of the two distinct arcs plus the remaining singleton) and one three-path cover. Thus their cover polynomials differ by z:
```
L_A(z)=z+2z²+z³, L_B(z)=2z²+z³.
```
For any r≥1 append r−1 new vertices tied to every vertex including each other. The strict digraph gains exactly r−1 isolated vertices; each forces a separate singleton in every cover. Both polynomials multiply by z^(r−1), so
```
L_Anew(z)−L_Bnew(z)=z^r
```
with all other counts exactly equal, not just equal modulo M. The tied pattern is identical, and again the only changed strict direction is 1–2. Since n=r+2, the complement expansion gives H_weak(Anew)−H_weak(Bnew)=(-1)^2 r!=r!, nonzero mod M iff M∤r!. The strict Hamilton counts itself are equal (zero) whenever r≥2. Thus even giving the remaining full integer cover vector and the exact tied pairs cannot repair a missing surviving factorial order.

The weak counts themselves are explicit: Bnew has 2(r+1)! directed linear-forest contractions with negative sign plus (r+2)! with positive sign, hence Bnew=r(r+1)! and Anew=Bnew+r!. This is an all-size exact one-edge sensitivity despite identical retained cover counts.

## All prime-power cutoffs

For M=2^k, the exact needed maximum order is the largest r with v₂(r!)=r−popcount₂(r)<k (Legendre). E.g. mod 4 and mod 8 both require all orders 1,2,3. For an arbitrary integer modulus M=∏p^e, keep r until v_p(r!)≥e for every prime divisor; the same example proves the previous order cannot be discarded. The result also separates minimality of this **cover-count bank** from computation using other graph observables.

The present witness uses universally tied appended vertices, not a fixed-size missing rectangle throughout all n and not a statement about strongly connected strict digraphs. Such restrictions might have smaller banks; the unrestricted one does not.

Archive connections: [Worpitzky variance ledger](https://github.com/eliottcassidy2000/math/commit/9298ab53bacb6d05959cd2982f4de19705315402) tracks factorial-weighted ranks, [marked path-cover compiler](https://github.com/eliottcassidy2000/math/blob/9b4e1d914b0c90a34822b44105ba7215e0e34c90/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md) retains the named component count rather than only the scalar. Here the singleton suspension isolates one factorial coefficient exactly and supplies the minimality witness, not a general tournament existence theorem.
