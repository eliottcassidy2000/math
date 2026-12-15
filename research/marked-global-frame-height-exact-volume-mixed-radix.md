# Exact volume frame charts force mixed-radix digits

Start from the [marked determinant-one last-column comparison](https://github.com/eliottcassidy2000/math/blob/513cdf1a48cb2f0288b80c6214c89943bfd2e416/research/marked-global-frame-height-covering-radius-and-identical-local-smith.md). Keep the global coordinates fixed and read one cyclic congruence a·v mod M. For prescribed integral coordinate intervals of lengths b₁,…,b_d≥2 with product M, the following is an exact classification, not just an example.

**The box covers every target iff, after some permutation π,**
```
gcd(M_i,a_{π(i)}) = M_{i−1},  where M_i=∏_{j≤i} b_{π(j)}     for every i.
```
Thus a full box is either a mixed-radix system (with unit twists in the indicated quotients), or it misses residues. Translating intervals has no effect on the statement. This is the cyclic interval-factor case of the classical [Hajós factorization setting](https://acta.hu/download.phtml?id=2954); the short character argument below also gives the marked gcd list.

## Proof

Translate the coordinates to 0,…,b_i−1. With exactly M inputs, covering and bijection coincide. Let ζ be a primitive Mth root of unity. Summing ζ to the power of the image over the box gives zero by bijectivity. That sum factors into the d geometric sums Σ_{k=0}^{b_i−1} ζ^(k a_i). One of these vanishes, so the order of a_i in Z/M divides b_i and is nontrivial. Bijectivity also forces its order at least b_i (otherwise two points differing only in coordinate i collide). Its order is exactly b_i, so this entire digit interval maps onto a subgroup. Quotient by that subgroup: the other digit intervals map bijectively onto Z/(M/b_i), because a collision of quotient sums could be repaired by that subgroup digit and contradict original uniqueness. Repeat. Reading the quotient order backward gives the stated permutation and gcd condition. Conversely, remove the specified subgroup digit and induct down the quotient, then combine unique representatives. The gcd uses the current quotient modulus M_i, not M. Example: modulus six, lengths (2,3), weights (3,2), factors order two and three, so the box is bijective even though neither weight is a unit modulo six.

## Consequences for named height

For any M and d, the smallest possible worst marked height over the cyclic charts is the least R≥0 with (2R+1)^d≥M. The lower bound counts the box. Set b=2R+1, and use coefficients 1,b,…,b^(d−1); its centered box reads a consecutive interval of b^d integers, which covers every residue. If M=b^d with odd b≥3, equality forces exactly one coefficient of each order b,b²,…,b^d. Hence among named ordered coefficient tuples mod M there are d!∏_{j=1}^d φ(b^j) optimal charts. For M=9,d=2 these are 24 of the 72 surjective coefficient tuples. This is a classification at exact capacity, not a characterization when the box has slack.

Archive comparisons: [split affine norm Smith factors](https://github.com/eliottcassidy2000/math/blob/6bf23f41f4cb9df0ec6c9740d1ea8ae1ec53005c/research/witt-split-affine-partial-norm-smith-and-unequal-budgets.md) erase coordinate height under an integral basis change; [four-node marked seams](https://github.com/eliottcassidy2000/math/blob/eb5ba40be842d3bc15933943d26cf63c39acc84b/research/four-node-tiling-seam-antigluing-and-sandwich-wheels.md) require marks to survive even when scalar phase agrees; [tournament Hadamard ceiling](https://github.com/eliottcassidy2000/math/blob/803502f32ea152c074e3b19245ef8b936f22d0ef/01-canon/theorems/THM-472-tournament-hadamard-ceiling.md) is another equality-case investigation for fixed named coordinates. These are structural prompts, not reductions. Nothing here supplies a source-selected global shtuka chart.

Brute-force replay: 21,688 coefficient tuples across box shapes (2,2), (2,3), (3,4), (3,3), (2,2,3), (3,3,3); direct residue enumeration agreed with the recursive gcd criterion throughout.
