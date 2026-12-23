# The positive rank-16 lattice intrinsically reconstructs its ten E8 fibers: full isometry group 2.A10

Follow the [rank-16 positive even 5-modular form and 2400 shell](hadamard-ten-sheet-positive-five-modular-lattice-2400-shell-20261223.md) and Nemenyi's independent slope group 2.A9 and root transitivity (7fba36761771e51ad8a3464484b7a9b401cf2740). The ten named sheets do not have to be supplied as extra structure: one relation on the minimal shell reconstructs them. This proves the FULL lattice isometry group, not just the subgroup preserving previously marked sheets.

Let L=E8 and Q on L⊕L be the form from the preceding note. Its 2400 norm-six vectors partition into the ten disjoint fibers
 S_infinity={(0,r):r an E8 root},
 S_A={(r,A r):r an E8 root}, A=0,I,U_1,...,U_7.
Indeed the named stabilizer is transitive on the sheets, and each fiber has 240 norm-six vectors because an orthogonal paravector slope gives Q(r,Ar)=6 (or transport the infinity roots). The previous total shell count is exactly 2400, so this list exhausts it.

For any shortest vector x define its marked-intersection neighbor set
 N(x)={y shortest: |<x,y>_Q|∈{1,2}}.
This is intrinsic to Q; no sheet labels or coordinates are needed to compute it.

**Theorem.** Two shortest vectors x,y belong to the same one of the ten E8 fibers iff
 |N(x)∩N(y)|>1000.
Consequently the partition and the real/rational spans of all ten sheets are intrinsic to the lattice metric. Its full integral isometry group is EXACTLY the nonsplit double cover 2.A10, order 3,628,800, from the previous named transport theorem.

## 1. Exact finite fingerprint

Using x=(0,e_0+e_1) as a fixed root on infinity, the 2400 y give the following entire census. For transparency the second column counts signed vectors, so ±y both appear.
| pair type | number y | absolute inner product | common N-neighbors |
|---|---:|---:|---:|
| same ray |2|6|1512|
| same fiber, orthogonal |126|0|1080|
| same fiber, nonorthogonal |112|3|1026|
| different fiber |144|3|966|
| different fiber |1008|1|942|
| different fiber |504|2|924|
| different fiber |504|0|948|

The gap between the closest cases is 1026−966=60, a robust exact discrete cutoff. One raw inner product cannot separate zero or three across vs within fibers; two relational reads via common neighbors suffice.

Here is a reproducible pure-integer replay:
- Represent each E8 root by doubled coordinates: 112 vectors with two entries ±2, remaining zero; 128 sign vectors with even number of minus signs.
- Generate all fibers as above; for doubled root r use U_L r=(1+sum e_i)r/2, integer octonion multiplication in the Cayley-Dickson basis of the E8 note.
- If x=(u,v) and y=(c,d) are represented by doubled coordinates, put W=(3,1,1,1,1,1,1,1), Wbar=(3,−1,−1,−1,−1,−1,−1,−1).
 8<x,y>_Q = dot(6u−Wbar*v,c)+dot(6v−W*u,d).
Here star denotes octonion multiplication, all arithmetic integer. Compute the vector of abs-inner-product values with fixed x, then for each y count all z whose two values are both in {1,2}. Classify by the actual fiber label for verification only.
Full absolute-inner-product pair histograms for all seven observed types (7×7 table indexed 7|<x,z>|+|<y,z>|):
[{"same":2,"diff":0,"inner":6,"hist":[630,0,0,0,0,0,0,0,1008,0,0,0,0,0,0,0,504,0,0,0,0,0,0,0,256,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2]},{"same":126,"diff":0,"inner":0,"hist":[180,208,128,112,0,0,2,208,480,240,80,0,0,0,128,240,120,16,0,0,0,112,80,16,48,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,0,0,0]},{"same":112,"diff":0,"inner":3,"hist":[180,270,108,72,0,0,0,270,450,234,54,0,0,0,108,234,108,54,0,0,0,72,54,54,74,0,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0]},{"same":0,"diff":144,"inner":3,"hist":[210,280,98,42,0,0,0,280,420,224,84,0,0,0,98,224,98,84,0,0,0,42,84,84,44,0,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0]},{"same":0,"diff":1008,"inner":1,"hist":[160,260,140,70,0,0,0,260,426,210,110,0,0,2,140,210,96,58,0,0,0,70,110,58,18,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,0,0]},{"same":0,"diff":504,"inner":2,"hist":[160,280,138,52,0,0,0,280,420,192,116,0,0,0,138,192,120,52,0,0,2,52,116,52,36,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,0]},{"same":0,"diff":504,"inner":0,"hist":[160,268,128,72,0,0,2,268,400,220,120,0,0,0,128,220,108,48,0,0,0,72,120,48,16,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,0,0,0]}]
Neither the relation nor the threshold uses those labels after verification.

## 2. Why one root certifies every pair

The already proved 2.A10 name symmetry is transitive on fibers. Its infinity stabilizer contains transformations inducing U_L up to central sign on the vertical E8 roots: compose the affine simplex reflections swapping 0,1 and 1,U_L. The resulting linear left-hand factor is U_L−I=−U_L^-1, so combining with the global −I gives the claimed generators (inverses do not change the generated group). A direct exact BFS from doubled root (2,2,0,...,0) under seven U_L visits all 240 roots (also Nemenyi's independent slope-group proof). All 240 visited vectors have doubled squared norm8 and belong to E8. Hence the full named group is transitive on the entire shortest shell. The fixed-root test therefore covers every pair, no claim about pair-orbit classification required.

## 3. Intrinsic recovery forces the full isometry group

Any integral isometry of Q permutes the norm-six shell, and preserves N-neighbor intersection counts. The threshold recovers the ten fibers without external markings. Each fiber spans its sheet over Q (E8 roots span), so any such isometry preserves the unordered ten-sheet configuration. The previous [integral name stabilizer theorem](hadamard-fano-ten-bank-E8-height-three-spin-A10-20261223.md) says that group is 2.A10. Conversely all those actual lifts preserve Q. This proves equality, with no lattice database or classification lookup.

On the 1200 antipodal root pairs, the intrinsic fiber sizes are 120 and the common-neighbor counts halve. Nemenyi's root stabilizer PΓL2(8) in A9 is then exactly the line stabilizer in A10 (order1512), so all 1200 antipodal shortest-vector lines form the coset space A10/PΓL2(8). This follows also from transitivity, the canonical sheet partition, and its known action. The parity/binary transport survives as an ACTUAL metric automorphism group.

Archive bridges: [E8 tournament score lattice](https://github.com/eliottcassidy2000/math/blob/f03e80d5bbefc278f0216a9c3b208c7aa0909ac9/01-canon/theorems/THM-868-e8-bridge-score-lattice.md), [Petersen/1440 common frame](hadamard-hurwitz-five-sheet-stabilizer-binary-icosahedral-equal-sign-1440-20261223.md), [64-tiling weighted gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md), and [same-mark positive 5-modular lattice](hadamard-ten-sheet-positive-five-modular-lattice-2400-shell-20261223.md). The integer distance threshold is precisely the kind of two-order observer missing from mere pairwise overlap counts. This is a full isometry determination for the constructed object; no novelty claim relative to the existing modular lattice classification.
