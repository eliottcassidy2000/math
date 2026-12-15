# Two signed Collatz rails through the Fermat offset sieve

Start with the [central odd-table chart](../05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md), the [one-eighth wedge](../05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), [marked Bott stabilization](../05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md), and [the full offset square sieve](fermat-orientation-uniform-square-root-offset-sieve.md). The new results concern named prime-power lifts and interval counts *conditioned on a prescribed two-sided rail*. No second orientation, Fermat-prime theorem, or Collatz convergence follows.

## The same parameter in the table and the sieve

For the old table of modulus m=8h+ε, ε=±1, the central pair is 2h and n=6h+ε. Thus h=(n−ε)/6: the sign comes from the **modulus** m≡ε mod 8, not from n mod 8 alone. The table corresponds to the actual two-halving signed odd step (3m+ε)/4=n. For ε=−1 this is the signed minus map, not the usual positive 3m+1 rule.

Keep the same marked table family and the same two-halving letter at each step. The output is another modulus in the family exactly when 4 divides h, and the new parameter is 3h/4. The reverse step within the family exists exactly when 3 divides h, and replaces h by 4h/3. Consequently a supplied h admits j forward steps and k backward steps, with the endpoints still on the marked rail, **if and only if**
```
4^j 3^k | h .
```
This is an exact cylinder, not an eight-step arithmetic period. Marking the affine corner keeps the h coordinate; reducing an affine map in an unrelated odd table does not enforce the integer divisibility guard.

Now take M=2^(2^(N−1))=S² and the orientation offset square b²=2Mh−h²+1. On any interval of length H, restricted to this two-sided rail, the full square sieve from the archived theorem gives
```
O(1 + sqrt(H/(4^j 3^k)))
```
surviving integer offsets, uniformly in N, j, k and interval position. Write h=4^j 3^k u. For every odd prime p≠3 not dividing M²+1, the map from u-residues to h-residues is a bijection, so the completed-circle square test retains exactly the old number of classes. Run the same [Gallagher larger sieve](https://www.impan.pl/en/publishing-house/journals-and-books/acta-arithmetica/all/18/0/97714/a-larger-sieve) on the shorter u interval; deleting p=3 changes the sieve denominator by only an absolute constant. Length below one is trivial. If using only the weaker two-neighbor sieve, the same affine argument gives O(X/log(2+X)) with X=1+H/(4^j3^k). The full-square bound is stronger and makes clear that the rail is a thinning of candidate offsets, not a statement that all actual offsets have long rails.

## A prime’s type decides where a lift can thicken

For ε=±1 factor the offset relation exactly:
```
b²−2εM = (h−ε)(2M−h−ε).
```
Let ℓ be odd and k=v_ℓ(h−ε)>0. The root ρ of 2ε in Z_ℓ chosen to agree with b/S mod ℓ is unique, and the other root differs by a unit. Therefore
```
v_ℓ(b/S − ρ) = k + v_ℓ(2M−h−ε).
```
A root sign is a genuine mark, and the second term is measured at the *reflected* offset 2M−ε−h. Put a=v_ℓ(M−ε). Then if k≠a the exact lift depth is k+min(k,a); if k=a, cancellation between the two local units can increase it. This follows by writing the second factor as 2(M−ε)−(h−ε). At ℓ|h the original h-lane has no extra thickness: v_ℓ(b−η)=v_ℓ(h) at the selected sign η, because 2M−h is a unit.

There is a clean split of the Bott-labeled types. In the plus h−1 lane, a thickening is impossible at ℓ≡7 mod8: if M≡1 there then the order of 2 divides a power of two and also ℓ−1, whose 2-part is only two. Order at most two would force ℓ=3 or a divisor of 2−1, not class 7. In the minus h+1 lane, a thickening is impossible at ℓ≡3 mod8: if 2^(2^(N−1))=−1 then 2 has order 2^N≥4, impossible in this class. Thus only the **double-split class 1 mod8** can add digits beyond the marked neighbor depth, even though the single-split classes 3 and 7 are legal in one lane.

There is a compatible exact dyadic read. If r=v₂(h)≥2 and s=v₂(M), then b is odd and at its selected sign the depth is
```
v₂(b−η) = r + v₂(2M−h) − 1.
```
The opposite sign has depth one. Therefore for r<s+1 the paid depth is 2r−1, for r>s+1 it is r+s, and at equality there is an extra cancellation digit test. In particular the two-halving forward rail pays at least 2j bits of h and, before the rung boundary, at least 4j−1 bits of the chosen root. This is a specific square-root lift, not a periodic length inferred from the eight residues.

## What the signed wedge forgets, and what the period eight means

For an odd modulus m the wedge stores products only up to signs and factor swap. Its diagonal correction for the signed unit product {2,−2} is governed by the actual roots of the two values, not by a Jacobi sign on the whole modulus. At each prime power, the permitted sign sets are:
```
ℓ mod 8   signs ε with a square root of 2ε
1         both
3         − only
5         neither
7         + only
```
After CRT the global wedge needs a **single common sign** on all factors. If m contains both a class-3 and a class-7 prime, all local signed walls can be nonempty but the global wall is empty. At m=21, the mod-3 root exists only for −2, and the mod-7 root only for +2. The old wedge formula then gives φ(21)/4=3 signed orbits, not a fourth orbit from a fictitious globally consistent diagonal. Conversely when a sign is globally feasible, all its 2^ω(m) named root choices survive, by Hensel and CRT. This separates taking a quotient by one diagonal sign from taking a product of local sign quotients.

The mark (χ₂,χ_−₂) is a character record for odd multiplication modulo eight, with all four values distinct. Its product χ_−1 distinguishes the complex-center odd Clifford rows (1,5) from the split-center rows (3,7). In the latter two, the same distinction singles out quaternionic type at 3 and real type at 7 in the negative-square convention. [Atiyah–Bott–Shapiro's table and stabilization](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) put this in the real Clifford algebra, where adding eight tensors with M₁₆(R); it does not supply a Collatz return or a prime-power lift. The exact transport here is of the **two character bits and the lost global sign**, not of a Bott-periodic dynamical operator.

Checks: 552 finite prime-power root comparisons and 73,728 forward/backward rail-window cases, in addition to the algebraic proofs.
