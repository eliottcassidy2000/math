# A passing rank-six corner cannot transpose any two tensor legs

Continue the [corank-one pencil and border criterion](lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md) and the [linear autotopism exclusion](hadamard-rank-six-probes-no-fixed-free-jordan-involution.md). For a passing rank-six corner, the group of tensor symmetries allowing leg permutations is either trivial or C₃. In the latter case its generator admits a chart that is an ordinary cyclic permutation. No leg transposition survives, **including one that acts nontrivially on its fixed leg**. This does not establish existence of either remaining kind of tensor.

## Three odd-rank slice families

View the pencil as a trilinear form T on three six-dimensional binary spaces. By hypothesis the two null-partner functions from the parameter space are bijections on its nonzero points. Consequently every nonzero slice in *each* leg has rank five. For example, slicing at a nonzero input x, the kernel in the parameter variable is exactly zero and the unique parameter with right null x. Slicing at a nonzero element of the third leg uses the left null permutation in the same way. This argument does not assume a common chart for the three legs.

## A fixed-leg twist would give an alternating slice

The homomorphism from leg-permuting symmetries to S₃ has kernel the ordinary linear autotopism group, which is trivial by the linked exclusion. If a symmetry projects to a transposition it therefore squares to the identity. Transport the basis of one swapped leg to the other through its action, so in these charts its invariance reads
```
T(x,y,z)=T(y,x,Sz),
```
with S²=1 on the unswapped leg. Put y=x. This forces T(x,x,(S−I)z)=0 for every x,z. If S−I is nonzero, take any nonzero z' in its image. The slice T(−,−,z') is alternating (its diagonal vanishes in these transported charts), hence has even rank. That contradicts rank five. So S=I.

After S=I, fixing the third leg makes all its nonzero slices symmetric. On the common first-two-leg space define D(x)(z)=T(x,x,z). The map D is linear in x over F₂. It is onto: a nonzero annihilator z would give an alternating rank-five slice. Thus D is one-to-one. For each nonzero x there is also a unique nonzero y with T(x,y,−)=0, by the three odd-rank slice families. Symmetry makes that partner map an involution. It acts on 63 points and has a fixed point, contradicting D(x)≠0. This rules out even a single transposition, not just a fully symmetric S₃ chart.

## What remains

If the leg-permutation image is nontrivial it must now be C₃. A lift of its generator has cube in the trivial linear-autotopism kernel. Transport a basis around the three legs using that lift; after the third transport it is unchanged. Thus any apparent twist on a 3-cycle is removable by independent linear changes of charts. A true cyclic-only witness still needs a cyclic trilinear form with all the required ranks and border receipts. The unrestricted asymmetric witness problem also stays open. This concerns the abstract seven-probe corner, not the full automorphism tower or a halting-problem compiler.
