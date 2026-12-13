# A single Pascal parity halves the exact wedge-modulus budget

In the [two-contrast wedge](https://github.com/eliottcassidy2000/math/commit/89d11ea3adf2f590a4b242b8934a68ac0c0694eb), a three-parent strip (a,b,c) has contrasts U=a−c, V=a+c−2b. The two-cut height is h=min(|U|,|V|), and |U|+|V|=2max(|a−b|,|c−b|). Both contrasts have the same parity P, which is also the final cell's Pascal parity. Let ρ_m(z) be the centered absolute residue, min(z mod m,−z mod m), for odd m≥3.

**Exact positive result.** With just P and the two signless colors ρ_m(U),ρ_m(V), one recovers the entire integer height h whenever the two immediately preceding heights |a−b|,|c−b| are capped by m. In particular, for strips with raw cap H, every odd modulus m≥H works. The modulus may be composite. This is a different read from just multiplying the six factors in a single prime field, which needs prime q≥2H+1 in the worst case.

To lift either color r=ρ_m(z), set
```
L_m(r,P) = r     if r≡P mod 2,
           m−r   otherwise.
```
In fact this is ρ_(2m)(z): the two possible least magnitudes modulo 2m are r and m−r, and odd m makes their parities opposite. The answer is min(L_m(ρ_m(U),P), L_m(ρ_m(V),P)). To prove it, write u=|U|≤v=|V| after reordering. Since u+v≤2m, u≤m and is unchanged. Either v≤m and both are unchanged, or m<v≤2m and its reflected value 2m−v is still ≥u. Thus the true shorter contrast always survives the modular folding. Only the smaller two-cut height is decoded; the larger contrast may remain aliased.

**Sharp negative result.** If H≥m+1, even binary versus orange cannot be decided by these colors and the common parity, or even by the exact signed residues modulo m and the common parity. Compare (a,b,c)=(2,1,0) to (m+1,0,m−1). In both, U=2, and V is respectively 0 or 2m. Both have parity zero and identical modular data, whereas their two-cut heights are 0 and 2. Thus the threshold m≥H is sharp in this observation model.

The literal marked prime cells demonstrate why the parity matters: for strips (0,1,4) and (4,1,0), at modulus 5 both contrasts reduce to centered magnitudes (1,2), which alone would suggest a binary cell. Their common parity is even, so 1 lifts to 4 and 2 remains 2. The shorter contrast 2 is recovered in both cases, even though the two outer sheets have opposite orientation.

On an unbounded cone this gives a hierarchy, not a fixed finite palette or an orange-free line. A local preceding-height budget chooses m, and the pre-existing parity supplies the sheet. If using several prime moduli, the signed residue of each contrast can be CRT-assembled and then folded modulo their product. Independent signless reductions at each prime do not automatically give the signless reduction modulo the product; those phases are separate. For a physical no-overlap cover this certificate can be applied at a shared port without transporting both full input triangles.

Replay checked every strip at caps H=2,…,27 and odd moduli 3 through 2H+3, including the nonexistence of a binary color rule below threshold.
