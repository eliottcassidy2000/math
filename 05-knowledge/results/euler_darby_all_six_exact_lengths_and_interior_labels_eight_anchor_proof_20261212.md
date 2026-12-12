# Eight virtual anchors defeat the full six-length Darby reader

This closes both length couplings left in [the five-exact-length theorem](https://github.com/eliottcassidy2000/math/commit/d29cc52d7ed49e1064f010107bbf51d1149b8a0a), without trying to make exterior lengths equal. **On Darby's actual Γ₁, a finite palette that reads all six exact exterior run lengths, every exact numeric label and mark in the three interior runs, and any fixed finite transition-monoid product of the exterior marks has a monochromatic triangle.** The exterior automaton in this statement reads marks, not arbitrary exterior numeric labels; the earlier numeric-automaton barrier did not combine that stronger input with exact lengths.

## Common fingerprints and the arithmetic of both ends

Use [the split-box minimal-ideal construction](https://github.com/eliottcassidy2000/math/commit/efd3bacab42db9482d77aa47887071f837f54b7c) with a length-mod-L component adjoined to the mark monoid, taking L divisible by an eventual period of the ordinary mark's transition. Use its seven-C schedule, with all three B interiors before the three A interiors. Its programmable common exterior tuple now fixes length residues as well.

On an edge of type (s,t), its exact interiors are E(s,t−s)=(u^(t−s),u^s t_mark u^s,u^(t−s)). Call the initial and final exterior lengths of the first endpoint a and a', and the four cumulative exterior lengths of the second endpoint D₁,D₂,D₃,N. Write ℓ,r,d,n for the common residues of a,a',D₂,N. All shape parameters are multiples of L. In a triangle of types AB=(p,r_type), AC=BC=(q,p), the second-endpoint B prefix on BC has length D₂(AB)−(2p+1), and its final B run has length N(AB)−D₂(AB). Thus d≡ℓ+1, n≡ℓ+r+1 mod L. The two outer lengths on AC exceed their AB counterparts by r_type−p, respectively, because they absorb precisely one flank each.

Normalize using integer constants c_L≡−ℓ and c_R≡−r modulo L:
```
X = a+t+c_L,                Z = a'+t+c_R
Y1 = D1 + c1,                Y2 = D2−s+c_L−1
Y3 = D3 + c3,                Y4 = N+c_L+c_R−1,
```
where c1 and c3 negate their respective common residues. All these coordinates are multiples of L. The normalization is invertible at a given type. Exactly, not just modulo L,
```
X(AB)=X(AC), Z(AB)=Z(AC),
X(BC)=Y2(AB), Z(BC)=Y4(AB)−Y2(AB).
```
The shared C total gives Y4(AC)=Y4(BC).

## Represent the difference by a common pair of anchors

Read each edge using eight increasing virtual anchors ordered
```
a0 < a1 < b0 < b1 < b2 < b3 < b4 < a2.
```
Interpret X=a1−a0, Z=a2−a1 and Yi=bi−b0. In a physical triangle use one A triple α0,α1,α2 for the first endpoint of AB and AC. Use a B quintuple β0,...,β4 on AB; the first endpoint of BC uses precisely (β0,β2,β4). Use C quintuples (γ0,γ1,γ2,γ3,γ4) for BC and (γ0,γ1',γ2',γ3',γ4) for AC, with the same origin and final anchor. Each edge has the same displayed ordering of its eight anchors. In particular the subtraction N−D₂ is represented by the difference of two shared anchors, not by demanding that any sparse Ramsey set contain differences.

The choices can be taken successively from *any* infinite set H of positive multiples of L:
```
α0,α1; β0,β1; β2; γ0,γ1,γ2,γ3;
γ1',γ2',γ3',γ4; β3,β4; α2 .
```
α1 is tuned at A's initial preparation, β1 at B1, β2 at B's initial active preparation, the C cut anchors at ends of C1,…,C7, β3 and β4 at B3 and B4, and α2 at the final A closure. Here commas between virtual origin anchors do not take any physical labels. Each new target length is a fixed shift of the newly selected anchor minus an already fixed origin, so taking the anchor high enough makes it feasible with the required residue.

For completeness, the control is affine with slope one in a single finite countdown, as in the four- and five-length constructions. In a completed adjustable batch reserve the last finite countdown of a final legal e program; increasing its selector by multiples of L keeps its monoid value and increases length by the same amount. Put this adjustable piece after any surplus top quota in final batches. For A and B's initial preparations tune the first active countdown exactly as in the five-length proof. The only new partial batches are C2 and C5, which end in P' before their matching Q. Tune the second finite selector of that active block, pause at a fixed sufficiently large residual that is a multiple of L, and resume in the next batch. The added ordinary labels leave the P' fingerprint unchanged by eventual periodicity of the ordinary transition, and leave the Q fingerprint unchanged because the residual is fixed. This gives the required cofinal length tuning even in those two split batches. No tuning changes how many complete ω² blocks were preprogrammed or the phase of any exact interior.

## Keep the exact numeric interiors in the same Ramsey tuple

For each edge the first interior lies between its b1 and b2 choices, the middle between b2 and b3, and the final interior between b3 and b4, except that the shared b2 for AB is chosen at B2 preparation before B's fixed-size internal itinerary, which is exterior on AB. This is why that earlier b2 choice is needed. The physical order of the three interior pieces is compatible with all three edge tuples: A's three AC pieces all lie in AB's middle piece and B's BC pieces precede them. During the construction choose each exact interior label from H above every anchor or physical label chosen previously; choose each subsequent anchor from H above all prior choices and above the next countdown lower bound. Interior ordinary steps allow arbitrary later labels. The only exact internal selectors in the itinerary can be required to be zero modulo L, because their prescribed right lengths are multiples of L. This imposes no further restriction on H. Thus each edge sees the same template of anchors interleaved with its exact labeled interiors.

For any finite b-color palette use the finite shift graph on 2^b+1 type labels scaled to sufficiently large multiples of L. For each of its finitely many types, color the (8 + number_of_interior_labels)-subsets of the positive multiples of L by the given palette of decoded lengths, exact labels, marks, and common monoid tuple. Arity is fixed separately for each type. Use an arbitrary default for unattainable observations. A finite succession of infinite Ramsey thinnings yields one common homogeneous H for every type. The shift-graph chromatic bound gives adjacent types of the same color. The programmed physical triangle of exactly those types now uses only H for its anchors and interior labels, so it is monochromatic.

This does not claim the exact lengths are identical, nor does it contradict their [strict shifts on all sixteen bare skeletons](https://github.com/eliottcassidy2000/math/commit/4a46a2a6eb0b8db5da2882cd8762ec4cfa51a4a8). It makes those strict shifts conform to one uniform tuple ordering by marking their two endpoints. It is an obstruction to this very broad reader class, not a proof of the unrestricted Erdős #592 prize case.
