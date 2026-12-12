# All six exact lengths, exact interiors, and arbitrary exterior mark automata fail jointly

2026-12-12. Combines the [local-group construction for arbitrary finite mark monoids](https://github.com/eliottcassidy2000/math/commit/efd3bacab42db9482d77aa47887071f837f54b7c) with the [single interleaved Ramsey word for all six lengths and exact labels](https://github.com/eliottcassidy2000/math/blob/91bdee03d70044f7d0d074f4dfb4a43ba313427d/05-knowledge/results/riemann_erdos592_darby_six_exact_exterior_lengths_with_numeric_interiors_20261212.md).

**Theorem on Darby's actual Γ₁.** The reader may combine exact numeric labels and marks in the three interior runs, all six exact exterior lengths, and the value of each exterior marked word in any fixed finite monoid. No finite palette of this joint data avoids monochromatic triangles. The exterior monoid may be noninvertible and noncommutative. It may summarize arbitrary finite automata on the three marks, but not arbitrary tests of the actual exterior numeric labels.

## The local group fixes residues, though not the group-program residues

Let ℓ be a positive common multiple of any eventual period of the ordinary-mark element U. Apply the local-group proof to the product of the given monoid with the cyclic length read modulo ℓ. Use shapes with p,q,k,p−q sufficiently large multiples of ℓ. Denote by e the local idempotent obtained from complete spare blocks, and write F for the eventual idempotent ordinary power along multiples of ℓ. In the notation of the local-group proof,
```
P = TF,       P' = TFTF,       Q = F(TF)^jB,
W = P'Q,      g = (eWe)^(-1).
```
The chosen eventual exponent j in Q is fixed modulo ℓ; the actual number of ω segments can be increased in the allowed congruences. The exponent for the top selector's spare-block budget is determined by the number of blocks in an e program and need not be ℓ.

All three edges have identical literal exterior products. For the first endpoint's two exteriors these are B g P and Q e; for the four exteriors of the second endpoint they are B e, g P', Q e, e. Because an idempotent has length zero modulo ℓ, length phases of e,F,P,P',Q,g are respectively 0,0,1,2,j+1,−j−3. Therefore the first endpoint's leading and trailing exterior lengths have residues −j−1 and j+1. The four cumulative second-endpoint lengths (D1,D2,D3,N) have residues (1,−j,1,1). The first endpoint's total R has residue 1. This differs from the global-group program, but the two shared normalized slots still have the **same** residue.

For each type (s,t), use X=a+t+1 and Z=D2−s as before. Choose the normalized entries
```
X+j, D1−1, F1, Z+j, F2, D3−1, F3, N−1, R−1
```
in one infinite set of multiples of ℓ; here F1,F2,F3 are the exact numeric lists, not the ordinary-power element F. Fixed additive offsets are part of the decoding of the Ramsey word. On the lifted triangle X(AB)=X(AC), Z(AB)=X(BC), N(AC)=N(BC), N(AB)=R(BC) and R(AB)=R(AC), just as before. The offsets match at each equality. In particular a normalized slot need never be selected twice in different residue classes.

## Exact length tuning survives the pauses

Whenever a batch ends with a complete-block program, choose its last finite selector last. All programs use cofinally large selectors. Increasing that last selector by a multiple of ℓ changes the total batch length with slope one and does not change its literal transition product, because the ordinary power is already in its eventual period. If necessary extend any terminal e program by another nonempty e program, retaining its value. The extra full blocks are counted before the top selectors. For a final batch, put the tunable program after any surplus blocks.

The first active countdown in A's preparation and B's preparation still tunes X(AB)=X(AC) and Z(AB)=X(BC). In C's two paused batches C2 and C5, use the **second** active countdown selector for the adjustment. Fix a positive, sufficiently long remainder in the required residue and pause at exactly that remainder; the consumed ordinary prefix is affine of slope one in the selector. Keeping its residue and using enough ordinary positions preserves P'. The remainder then closes through the prescribed Q in C3 or C6, after which the final e program supplies the next independently tunable cut. No move changes the length of an exact interior itinerary. Every other required cut is at the end of a batch with a tunable completed block. The only actual interior selectors with a residue constraint open the second countdown of the fixed itinerary and can be chosen in the same infinite multiples-of-ℓ set.

Thus the chronological assignment of the interleaved length-and-label word works unchanged, choosing every free entry above all previously chosen entries and used coordinate labels. All cut lengths may vary, but the six transition products are literally the original common products, not merely their modular shadows.

For a palette of b colors, homogenize these fixed-arity words for the finitely many shift types on 2^b+1 ordered labels, after a large multiple dilation. The resulting common infinite set permits the prescribed ordinal lift, and the shift graph supplies a monochromatic triangle. This does not resolve Erdős #592: it rules out an enlarged class of finite palettes on Darby's witness, not edge colorings with unrestricted exterior information.
