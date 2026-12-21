# Mod-3 homology detects the Riesel Prym overlap before any polarization

The [A2 polarization calculation](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md) and [its independent integral gluing proof](https://github.com/eliottcassidy2000/math/blob/72d83da3e133c3cb5a25bf6699d6c4d7631595aa/research/lagrange-riesel-prym-integral-a2-and-marked-three-gluing.md) identify the order-nine overlap on the marked genus-four triple cover. It can also be read from the **integral** deck module alone. A rational eigenspace or an abstract deck automorphism tower does not give this reading.

Let X→B be the connected unbranched cyclic triple cover of a closed oriented genus-2 surface, t its deck generator, and R=Z[C3]. Mark the base so that a_1 maps to t and the remaining three standard generators map to 1. Such a marking exists: the nonzero class in H¹(B,F3) lifts to a primitive integral class (choose coordinates in {0,±1}), which extends to a symplectic basis and is carried to the first coordinate by a surface marking.

Lift the one-vertex presentation complex, with 2-cell word [a_1,b_1][a_2,b_2]. The chain modules are R→R⁴→R. The boundary to degree zero has only the a_1 entry t−1. The lifted attaching word gives only the b_1 entry t−1 in degree two: its a_1 occurrences cancel, its b_1 occurrences run on sheets t and 1, and all contributions from the second commutator cancel. Therefore
```
H₁(X,Z) ≅ Z² ⊕ R²
```
as a deck module: the a_1 summand contributes the multiples of the norm N=1+t+t² and the b_1 summand contributes R/(t−1); both are free rank-one trivial modules.

On each R factor the invariant lattice is Z·N and the norm-zero lattice is the augmentation ideal I=(t−1)R. Their sum has index 3 since the quotient modulo I is Z and N maps to 3. Hence
```
H₁(X,Z)/(H₁(X,Z)^t + ker N) ≅ (Z/3)².
```
For the actual holomorphic cover, these two sublattices are the lattices of the base image and connected Prym in their complementary rational subspaces. As usual the kernel of addition of those two subtori is their integral lattice-index quotient. This recovers the order-nine gluing independently of the curve and, in the reflection frame of the A2 calculation, identifies the same abstract group as the anti-diagonal E[3].

There is a smaller observable than the whole lattice. Modulo 3 each regular module is F3[u]/u³ for u=t−1; the full marked H₁ therefore has Jordan blocks **3,3,1,1**. If instead one splits the invariant and norm-zero lattices before reducing, their blocks are **2,2,1,1,1,1**. The rank of the square of t−1 is 2 in the glued state and 0 in the split one. It measures the two mixed directions lost by separate reductions, without calculating a period matrix or attaching a chosen arithmetic model. Neither this cover comparison nor its torsion group proves a Riesel obstruction.
