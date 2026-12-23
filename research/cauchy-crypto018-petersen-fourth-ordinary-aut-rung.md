# Fourth ordinary Aut rung of the physical Petersen stabilizer: exact 2-group census

Ordered cycle 59/223, directory 000018, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent finite group theory. No cryptographic construction or attack. Continues the induced-Petersen stabilizer tower c35c1fc269740d267fc11ff379c9904754cc3e24. The peer ordinary Aut rung work (09de91a7e47dbb961b1327f9cea9f2c66af863b6) is the complementary exact centerless-factor tower, not a halting result.

## Result

Write the seed group as G0. The previous result gave
G1=S5×D8 (960),
G2=S5×P2, P2=D8×C2 (1920),
G3=S5×P3, P3=Z(P2)⋊Aut(P2) (30720).
Here |P3|=256. The next rung is now exact:

G4=S5×P4, P4=Z(P3)⋊Aut(P3), |Aut(P3)|=16384=2^14,
|P4|=65536, |G4|=7864320.

Every listed rung is noncomplete. P3 is exponent4 and nilpotency class3; its center has order4 (elementary abelian), derived and Frattini subgroups both have order16, minimal generator count4. Aut(P3) is itself an exponent-four class-three 2-group, derived=Frattini of order128, minimal generator count7, center order4. Its induced action on P3/Φ(P3) has order4 (Klein four), kernel order4096. Its action on Z(P3) has order2, fixes a subgroup of order2, and all four central automorphisms in Z(Aut(P3)) act trivially there. Thus P4 has center order8, exponent4, class3, derived=Frattini of order256 and minimal generator count8. This is exact finite enumeration of an actual group, not a numerical tower fit.

## Group representation and direct-factor reduction

For any finite 2-group P, Aut(S5×P)=S5×(Ω1 Z(P)⋊Aut(P)). The stable derived subgroup is characteristic A5; its centralizer is exactly P. An automorphism preserves P and induces an automorphism of the quotient S5 (inner). Its remaining twist on S5 must land in Z(P) by commutation, hence factor through S5^ab=C2. Conversely every such twist and every automorphism of P are permitted. This supplies the recurrence until the 2-group factor ceases to be a 2-group. It is not assumed that this continues indefinitely.

Represent P2 as triples (a,b,c)∈Z4×F2² with product
(a,b,c)(a',b',c')=(a+(-1)^b a' mod4,b+b',c+c').
Name the standard generators r,s,t. Its automorphisms are exactly
r↦r^u t^v, s↦r^w s t^x, t↦r^(2y)t,
in lexicographic enumeration u=1,3; v=0,1; w=0,1,2,3; x=0,1; y=0,1. There are 64. Each choice is invertible and preserves the standard D8×C2 presentation. Order these maps by their five nested loops and call their indices A=0,...,63.

Write each center element as r^(2d)t^e with d,e∈F2. The map with parameter y sends (d,e) to (d+ye,e). Thus the exact P3 multiplication table has entries indexed 4A+2d+e with product
(A,d,e)(B,f,g)=(A∘B,d+f+y(A)g,e+g).
Composition A∘B is ordinary composition of the listed permutations of the 16 P2 elements, using lexicographic (a,b,c), a outermost, c innermost: index 4a+2b+c. P3 identity index 0.

## Exhaustive automorphism proof without generic group identification

The four named generators q=(5,80,12,16) generate P3; successive generated subgroup orders are 4,64,128,256. On each element compute signature:
(order, size of centralizer in P3, size of centralizer in derived subgroup, size of centralizer of square in P3, size of centralizer of square in derived subgroup, derived membership, center membership, number of square roots in P3).
These are characteristic. The respective candidate image counts for the four generators are 56,32,56,8; signatures are
4/32/8/256/16/false/false/0,
4/32/8/128/16/false/false/0,
4/32/8/256/16/false/false/0,
4/64/8/256/16/false/false/0.

For each initial generator prefix, construct its right-multiplication labeled Cayley digraph once, tracking a deterministic BFS tree from identity. For each candidate tuple of images of this prefix, follow that tree assigning a target element to every source element. Reject any repeated target (injectivity violation). Then check EVERY labeled Cayley transition, not just tree edges. Accept only consistent tuples. A consistent injective transition map is a homomorphism on the generated subgroup because every element is a positive word in the generating tuple and every word product is preserved. When the whole group is reached, it is an automorphism. Every possible automorphism preserves the signature and occurs in this search.

Exact census:
|prefix|attempted candidate tuples|accepted embeddings of prefix|
|--:|--:|--:|
|1|56|56|
|2|1792|1024|
|3|56320|4096|
|4|32768|16384|

Reproducible pseudocode (all coordinates binary except r and w; multiplication as above):
```
G = multiplication_table()
D = closure({commutator(x,y) for all x,y})
signature(x) = (... order/centralizers as specified ...)
candidates = [[x for x in G if signature(x)==signature(qi)] for qi in q]
for k in 1..4:
    tree[k], transitions[k] = BFS_right_multiplication(q[0:k])
prefixes=[()]
for k in 1..4:
    new=[]
    for old in prefixes:
        for y in candidates[k-1]:
            if y in old: continue
            im=old+(y,)
            F={identity:identity}
            for (vertex,parent,generator_index) in tree[k]:
                F[vertex]=G[F[parent],im[generator_index]]
            if F not injective: continue
            if all(G[F[x],im[j]]==F[y] for (x,j,y) in transitions[k]):
                new.append(im)
    prefixes=new
return prefixes
```

Automorphism composition is determined by the four image coordinates: reconstruct map a by the final BFS tree, then evaluate it on the tuple for b. A generating bank of the resulting 16384 maps (each represented by its four images) is:
(5,80,12,18),(5,80,12,48),(5,80,14,16),(5,80,44,16),(5,81,12,16),(5,88,12,16),(5,208,12,16),(7,80,12,16),(13,80,12,16),(21,80,20,16),(133,80,140,24).
Closure gives all16384, not a minimal generating bank. For independent invariant checks, count element orders 1:1,2:2111,4:14272; normal-close generator commutators to derive 128, then their commutators with all generators to derive4, then1. Normal-close squares gives Frattini=derived. Center obtained by commutation with each of these generators has order4. The center of P3 consists of indices 0,2,32,34, each involutory except identity; all maps permute it in exactly two ways, with common fixed indices 0,32. All four central automorphisms are in the action kernel. The 16 cosets modulo Φ(P3) can be named by ordered products of the four q's with binary exponents; in this coordinate system the four induced matrices each have 4096 lifts, fixing vectors 5,8,13 (nonzero).

## Further structure of P4

Because Z(P3)=C2², action of A=Aut(P3) on it is a group of order2. Its commutator subgroup [Z(P3),A] is the one-dimensional fixed line. Thus for P4, the derived subgroup is that line times A', of order2·128=256. Squares remain in this subgroup because A²⊂A' and a center-coordinate square contributes z+φ(z)∈[Z,A]. Therefore the Frattini subgroup again equals the derived subgroup. Its lower central series has sizes 65536,256,4,1: [Z,A] is fixed and A' acts trivially on Z since its action quotient has order2. It has exponent4 since each A element has order at most4, and the sum of four center coordinates over an action of order at most2 vanishes. The center of P4 is Z(P3)^A × (Z(A)∩ker(A→Aut Z(P3))) of order2·4=8. So the first complete rung is strictly beyond4. Computing Aut(P4) remains open in this work.

## Three past roots and limits

* Sylow peeling by quotient-cycle Frattini test 8e0146db14dc7f0dc0c616844c798a73867c3f46: the Frattini quotient removes the invisible 4096 lifts per visible map; it cannot substitute for the full automorphism count.
* Habiro Frattini cyclic escape classification 18583b1eb716f80c5ce32c971232a9c45e1aa58a: a quotient kernel retaining a cyclic mark differs from a characteristic full-group action, motivating explicit kernel calculation.
* Nilpotent normalizer corrections and affine class counts 4fbfca6bf09a337e136fdec5621f847efeca79ea: subgroup closure and actual nilpotent class, rather than equality of total orders, determine the next rung.

Abstract-structures automorphism-abelian-return-commutator-depth and automorphism-kernel-cyclic-rail-saturation distinguish actual full ordinary rungs from marked central return clocks. Here both class3 and an exponent-four recurring pattern persist from P3 to P4 despite growth by256, but no general iteration law or halting encoding is proved.
