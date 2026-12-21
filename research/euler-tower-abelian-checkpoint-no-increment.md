# An abelian checkpoint cannot increment through an abelian Aut block

The [mixed automorphism/extension clock](automorphism-tower-halting-marked-cyclic-extension-reformulation.md) uses an external nonsplit increment. A stronger obstruction than its cyclic split-padding restriction holds for **ordinary Aut**, even allowing arbitrary abelian padding at the checkpoints.

If G and Aut(G) are both finite abelian, then G is cyclic. Thus along a block of consecutive abelian tower stages, each nontrivial transition strictly decreases the group order. In particular no growing sequence of abelian checkpoints can be connected by entirely abelian Aut blocks, even with arbitrarily many steps and extra abelian registers. A nonabelian stage is necessary in every block that increases group order. This is not a no-go for the unrestricted halting conjecture.

Proof: a noncyclic finite abelian group has a Sylow factor with a direct summand X⊕Y=C_(p^a)⊕C_(p^b), 1≤a≤b. Use the two automorphisms
```
F(x,y) = (x + y mod p^a,y)
H(x,y) = (x,y + p^(b−a)x).
```
Extend them by the identity on all other factors. At (0,1), F H gives (1,1) while H F gives (1,1+p^(b−a)); these differ because a≥1. Hence Aut(G) is nonabelian. Conversely a cyclic G of order n has the abelian unit group of order φ(n), strictly smaller for n>1. Applying the same argument to every adjacent pair proves the claim.

The time spent in a contiguous abelian block is also effectively bounded: for even n>1, φ(n)≤n/2; for odd n>1, φ(n) is even and <n. Hence any two successive transitions in an abelian block from n>2 (if both are available) reduce order to at most n/2, and its length before either exit or reaching 1 is O(log n). This applies to blocks of exact actual groups, not to the abelian shadow of a nonabelian tower.

## A revised successor test

It is not enough to carry the Recamán visited-set register or the tournament control matrix as additional abelian factors. If both the original and intended output are abelian and the intended output is larger, a viable gadget needs an actual nonabelian excursion. A falsifiable intermediate target is therefore to find a uniform marked family A(r), where A(r) is finite abelian and |A(r+1)|>|A(r)|, and a fixed k≥2 with Aut^k(A(r))≅A(r+1). Then classify which state or border bits are still readable at that return. One can instead allow nonabelian checkpoints; the present obstruction supplies no restriction on those. Neither version is a halting reduction by itself.
