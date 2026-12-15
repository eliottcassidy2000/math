# Twenty-five slots are necessary and sufficient for four exact dyadic moments

The [earlier parity bank](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md) needs nine entries for three exact moments and seventeen when the fourth is requested only modulo 16. [Hadamard's even-power bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baba0f36162ffb304899c723e9c5cf6bce5b53f9/notes/dyadic-moment-odd-count-higher-power-bank.md) explains why several thin reads still control just the odd count. Here the full fourth moment is different: its next readable bit cannot always be supplied by 24 entries, and four marked residue classes suffice at 25.

**Theorem.** A quadruple (S,W,U,Q) in Z₂⁴ is the first four power sums of 25 dyadic integers iff
```
S ≡ W ≡ U mod 2,       Q ≡ W + 2(U−S) mod 8.
```
These conditions are necessary for any number of entries. No universal construction can use fewer than 25, **already if the fourth moment is requested only modulo 64**. Finite rectangular requests can be completed whenever consistent with the same two tests. This is a theorem about arbitrary dyadic inputs, not about allowing an additional shallow slip in the released Roth rows.

## Pick the odd count, then the four residue classes

Necessity follows termwise by parity, z⁴≡1 for odd z and 0 for even z mod 16, and z²+2(z³−z) congruent to the odd indicator mod 8. Let n be the representative of Q mod 16 in 5,…,20. Then n and 25−n are both at least five. Write K=2U−3W, H=Q−2W. The provisional tape has counts
```
(25−n−c, n−d, c, d) in residues 0,1,2,3.
```
Choose c,d by
```
c ≡ (H+n)/8 mod 4,
c+3d ≡ (K+n)/4 mod 4.
```
The right sides are integral: n≡Q≡W+2(U−S) mod 8 and S≡W≡U mod 2 imply H+n≡0 mod 8 and K+n≡0 mod 4. Choose c in 1,…,24−n and d in 1,…,n−1; both intervals contain a complete mod-4 period. So all four classes are occupied.

For the provisional moments S₀,W₀,U₀,Q₀ we then have
```
S₀ = S mod 4,    W₀ = W mod 8,
2U₀−3W₀ = K mod 16,    Q₀−2W₀ = H mod 32.
```
Indeed the raw labels of the provisional tape are n+2(c+d), n+4c, −n+4c+12d, and −n+8c in these moduli. The fourth label is the first chosen congruence. The second follows from Q+3n≡4W mod 16 (use n≡Q mod 16 and Q≡W mod 4). The third is the second chosen congruence. Reducing the third relation mod 8 gives the first because K≡2S−3n mod 8.

## An invertible four-coordinate lift

Choose one entry r in each residue r=0,1,2,3; move it by 4t, leaving the other 21 entries fixed. Write changes in the four normalized coordinates (S,W,K,H) as
```
A = ΔS/4
B = ΔW/8
C = (2ΔU−3ΔW)/16
D = (ΔQ−2ΔW)/32.
```
For one moved entry their exact polynomial contributions are respectively
```
t
rt+2t²
3 binom(r,2)t+(6r−3)t²+8t³
((r³−r)/2)t+(3r²−1)t²+8rt³+8t⁴.
```
The seed guarantees that the desired normalized target is integral. Mod 2, the value map has columns (A,B,C,D) equal to (1,0,1,1), (1,1,1,0), (1,0,0,0), (1,1,0,0) for r=0,1,2,3. This matrix is invertible. The Jacobian is also invertible: its third row differs from the value row by A and its fourth by A+B. Solve mod 2 and apply successive unit-Jacobian lifts; satisfying these normalizations exactly gives the requested four moments. This gives a bijection on the four moving parameters for each fixed seed and also constructs integers at any finite requested precision.

## Sharp obstruction at 24

Take (S,W,U,Q)=(12,20,40,84). This satisfies both stated compatibility tests. If a shorter tape realizes it, pad with zeros to length 24. Its odd count is n=4 or n=20 by Q mod 16. For any tape reduce its entries to r=0,1,2,3. The four normalized polynomials above are integral for **any** number of entries, so the same four seed label congruences hold, without assuming four classes are occupied.

For n=4 the congruences force c≡2 and d≡0 mod 4; hence d=0 or 4. For n=20 they give c≡0 and d≡2 mod 4; hence c=0 or 4. The follow-up mod-2 test in each family is:
```
 n   c representative   d representative   target (A,B,C,D) mod 2   forced zero
 4           2                  0                  (1,1,1,1)           B+C+D
 4           2                  4                  (1,1,0,1)           C+D
20           0                  2                  (1,0,1,0)           A+B+D
20           4                  2                  (1,0,0,1)           D
```
Each listed functional is zero on the columns of the occupied residues, but is one on the target. For the first two rows, any other c differs by four, changing only C,D by the same bit; for the last two, any other d differs by four, changing only C. Thus no other count in the family removes its obstruction. This is an analytic four-row certificate; the upper and lower bounds do not rely on a residue search. Every obstruction in the table needs Q only mod 64, while S,W,U can be supplied exactly. Hence the uniform slot budget jumps from [21 at fourth precision mod 32](https://github.com/eliottcassidy2000/math/blob/6161a325a3ecb9e2d7eebf5ba6396d3c790df852/research/ramanujan_roth_fourth_moment_mod32_sharp_twenty_one_20261215.md) to 25 at mod 64, then stays at 25 at every higher precision. [Shannon independently obtained the four-marked lift](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md); the additional argument here is the refined obstruction that also excludes every **unmarked** representation at length 24.

The contrast with the mod-16 fourth read is concrete: the residue only names n, but the next precision also asks for a compatible pattern of actual mod-4 occupancy classes. As in the [outer Witt composition read](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ec6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md), being able to evaluate a mark is not the same as independently assigning it. These are different local carriers; the comparison is about that distinction, not a transfer of a numerical bound to the Lean proof.
