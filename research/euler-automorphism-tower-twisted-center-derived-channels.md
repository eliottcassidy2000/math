# Some of the enlarged center is necessarily nonsplit

In the [fresh-rank center calculation](./automorphism-tower-twisted-core-rigidity-and-next-center-growth.md), put H=H_tw and F=Z(H)^l⋊Aut(H). Its center has rank 2l+2(m+4). At least 2l+2 of these central directions lie in F', so this is not an elementary abelian center that can all split off as a direct factor (unlike the three-step rank timer).

Write Z(H)=<u,z>⊕T and let W=<u,z>, its pointwise fixed space. The full center action contains each independent shear x↦x+b(x)u+c(x)z on T. Thus both u and z lie in [Aut(H),Z(H)]; in fact the latter is the entire Z(H), since GL(T) also spans T by differences. It follows immediately that the l copies W^l in Z(F) are contained in F'.

There are also two mandatory derived directions among the central displacements. Let X^vee have the basis with the X-normalizer swapping the coordinates b*,c* and fixing the other one, as in the fresh-rank calculation. Every character χ of H kills Z(H). Hence for w∈W and any such χ the map s_(w,χ):h↦h+w χ(h) (using additive notation on the center) is an actual automorphism of H, whether or not χ is invariant under every automorphism. It fixes Z(H), its square is identity, and the displacements with the same target line add. Choose α in the X-normalizer realizing the swap. Conjugation gives α s_(w,b*) α^(-1)=s_(w,c*), because w is fixed. Therefore
```
[α,s_(w,b*)]=s_(w,b*+c*).
```
The sum character is invariant under the full automorphism group, so this commutator is central in Aut(H); it also acts trivially on the new translation module Z(H)^l. Taking w=u,z gives two independent elements of Z(F)∩F', in the automorphism coordinate and hence independent of W^l.

More precisely the entire new translation module lies in F', so the exact question about the other central directions has reduced to the intersection of the central displacement space with Aut(H)'. This follows from the abelianization of a split semidirect product: its abelianization is the direct product of the module coinvariants and the quotient abelianization. The former is zero here. The two exhibited central commutators are forced by the swap and require no classification of characters of the next automorphism group.

For l=4, at least ten directions of the rank 2m+16 center are therefore trapped in the derived subgroup. This obstructs the specific split-center termination argument, not all other ways that the center could disappear in a later stage. No recurrent machine simulation is proved.
