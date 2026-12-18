# The same fourteen-slot construction gives prescribed tails in five figurate families

The [fourteen-slot centered construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) and [Hardy's half-centered branch](https://github.com/eliottcassidy2000/math/blob/6a5ef476200cc74cdd0638986bf173bf19c6d317/research/hardy-pollock-fourteen-octahedra-prescribed-heights-without-selector.md) already cover all sufficiently large prescribed tetrahedral and octahedral targets with fourteen pairwise distinct positive terms. This note shows that **every sufficiently large prescribed integer also has a representation with fourteen distinct positive cubes, icosahedral numbers, or dodecahedral numbers**, each in its own family. The same two input constructions suffice, with bounded translations and no residue-selector slot. This assertion is about the shared distinct construction, not best unrestricted bounds or smallest possible slot count.

## Transfer the complete interval, not just a single representation

Put F(x)=(x³−x)/6 and S=Σx, Q=Σx². All indices in the inherited constructions are positive and tend to infinity; tetrahedral F(x) is the standard number at index x−1. A simultaneous translation by integer h sends
```
S' = S+14h,   Q' = Q+2hS+14h².
```
It adds a constant to the F-total because S,Q are fixed. The affine cubic dictionary gives the following for the translated fiber:
```
octahedral        4ΣF + S'
cube              6ΣF + S'
icosahedral      15ΣF + (−5Q'+7S')/2
dodecahedral     27ΣF + (−9Q'+11S')/2 .
```
The halves are integers because Q'≡S' mod 2. Thus it remains to cover residue classes mod 4, 6, 15 and 27.

Restrict H to large multiples of six in both inherited constructions before translating. Write e=0 for the original moving pair and e=1 for the half-centered pair. In both cases m=0 mod 3, d=2 mod 3, and R=0 mod 3 in their moment formulas. Before translating, (S,Q)≡(1,2) mod 3 for e=0 and (2,1) for e=1. Also S has parity e.

- For cubes, translation moves S by 14, so each branch covers its entire parity class mod 6, and both together give all six. This is the same parity mechanism as in Hardy's octahedral case mod 4.
- For dodecahedra, **the centered branch alone suffices**. If B(h)=(−9Q'+11S')/2 then
```
B(h+k)−B(h) = k(77−9S−126h−63k).
```
The second factor is always 2 mod 3. Thus v₃ of every nonzero difference equals v₃(k), and h=0,…,26 gives a permutation modulo 27.
- Icosahedra have a genuinely different gate. Mod 5 the offset is S' and translation by 14 covers all five classes. Mod 3 the offset is 2(Q'+S'); it takes exactly the set {0,2} in the centered branch and {0,1} in the half-centered branch as h runs mod 3. This follows from substituting the two moment pairs above. The two branches cover all three, and the CRT chooses h modulo 15 independently for the mod-3 and mod-5 requirements. One branch at a fixed H phase cannot suffice by translations alone: the mod-3 read is a quadratic with nonzero quadratic coefficient, whose image has size two.

## From residue to prescribed size

For each family and each residue choose one e and one bounded nonnegative h as above. Now let H run over the sufficiently large multiples of six. The inherited F-interval in this fixed chart has polynomial endpoints, positive cubic leading term in its starting value, and length 4H³+O(H²). Translating the indices and applying the cubic dictionary preserves the length in the progression's own integer coordinates. The starting value changes by O(H²) between successive H, so the progressions overlap eventually in their fixed residue. Each chart covers a tail of that residue; the finite union proves the claim. All fourteen indices stay distinct after translation, and total index remains O(N^(1/3)). The sufficient cutoff is ineffective because the inherited distinct three-square completion has an ineffective threshold.

As a finite check, for H=6,12,18,24,60,252,1002, both modes and h=0,…,269, the 15,120 named residue evaluations give the full palettes of sizes 4,6,15,27. This replay tests the residue interface, not the inherited large-radius three-square theorem. Other published Pollock results address different term budgets without this common distinct, fixed-moment architecture.
