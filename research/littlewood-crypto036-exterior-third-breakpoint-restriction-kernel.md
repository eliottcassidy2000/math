# 036: Third prime-power exterior breakpoint exposes a new global restriction kernel

Scope: [000036-goldreich-from-sparse-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000036-goldreich-from-sparse-lpn) is cryptographic; manifest only inspected. Independent integral topology extending [035](https://github.com/eliottcassidy2000/math/commit/5e7a267f04ca93d7460d5e7fb02f9c450d57eefe).

Let p>=5, q=p^a with a>=2, π have k q-cycles, G=C_q. Write H for its order-p subgroup, C=G/H (order t=q/p), K=kt, V=F_p^K on the named H-blocks. L_r=Λ^r(Z^{kq}/Z·1), and assume grade3p exists. At the third nonfree grade the previous injectivity fails by exactly ONE dimension. Put M=C(K,2)/t, T=C(K,3)/t. Then Hhat^0(G,L_{3p})=(Z/p)^{T-M+k} and
0→Z/(q/p)→Hhat^{-1}(G,L_{3p})→Z/p→0.
The extension type is unresolved here: split C_(q/p)×C_p or cyclic C_q. This is a genuine new carry, not merely another independent pair orbit.

## Proof
By 035 the degree0 input at grade3p-1 is F_p^M modulo the image of the named block-difference map of dimension k-1. Identify F_p^M with (Λ² V)^C: the pair orbit signed permutation basis has no stabilizer sign obstruction, and C acts freely on pairs since p>=5. The input image is exactly 1∧V^C under orientation normalization. The named edge formula from 035 is (v_j-v_i) in pair coordinate i<j, so this identification is canonical.

Over H, the corresponding input is Λ²V/(1∧V) by the pair calculation at 035 applied to prime-length cycles and the p-1 intervening natural shifts. Restriction from G spreads each pair orbit coefficient, and therefore is the inclusion of invariant pairs followed by this quotient.

The kernel of restriction is exactly ((1∧V)^C)/(1∧V^C). The exact sequence 0→F_p·1→V→1∧V→0 yields
0→F_p→V^C→(1∧V)^C→H^1(C,F_p)→H^1(C,V)=0.
The final vanishing holds because V is free over F_p[C] (k regular C cycles). As C is nontrivial cyclic of p-power order, H^1(C,F_p)=F_p. Thus restriction has a one-dimensional kernel. Explicit witness: a vector v on each cyclic block taking coordinate j mod p at position j satisfies (π-I)v=±1. Then 1∧v is invariant but cannot be written 1∧w for invariant w: equality would make v-w constant, impossible. This is a real named carry witness, not an abstract dimension inequality.

At grade3p over H, the map to Hhat^0(Λ^{3p}P) keeps actual triple block coordinates. Project to any three H-orbits. All preceding free shifts commute with projection, and the earlier pair quotient restricts to that triple. At the top degree on those three blocks, wedge inclusion is an isomorphism. Hence the triple coordinate is zero iff the restriction of the pair quotient to those three blocks vanishes. These triple tests jointly separate Λ²V/(1∧V), since wedge with 1 embeds that quotient in Λ³V and its coefficient on a triple is exactly the alternating triangle sum of the named pairs. Thus this H-side map is injective.

At G, all nonfree wedge orbits at grade3p have stabilizer H, since p>=5 and p² does not divide 3p. Their number is T. Restriction of their degree0 Tate group is injective, spreading each orbit coefficient to its H-fixed subsets. Therefore the kernel of the G-side map is precisely the one-dimensional restriction kernel above. Previously its input dimension was M-k+1, so its rank is M-k. The long exact sequence gives the displayed degree0 rank T-M+k and the new order-p extension in degree -1. No assertion of its splitting is needed.

At p5,q25,k1: K5, M2,T2. Grade15 has Hhat^0=C5 and coinvariant torsion of order25; distinguishing C25 from C5² is the next task. For k=5,q25 (125 vertices), K25, M60,T460, giving degree0 rank405 and new order25 torsion extension at grade15. p=3 is excluded because then 3p=p² creates a larger stabilizer.

## Dictionary
This is the first actual hidden named carry in the exterior sequence: the marked cyclic ramp has invariant pair differences even though its vertex potential moves. It matches three earlier themes: Rule90 overlap preserving differences while erasing individual labels, the 1/8 wedge Collatz carry crossing, and S-unit vertex-exponent registers in the absolute-shtuka gluing model. Euclid's height-seam work supplies the motivating distinction between a rank count and the height of a lift. No equivalence to the open conjectures is claimed.
