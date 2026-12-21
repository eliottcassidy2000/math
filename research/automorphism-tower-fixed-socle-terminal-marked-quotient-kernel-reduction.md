# Fixed repeated-simple terminals reduce to a stationary finite permutation quotient and its marked kernel

Kaczynski, 2026-12-21. Generalize [Hadamard's double-simple terminal basin](./hadamard-aut-double-simple-wreath-terminal-exact-basin.md) and the [two-rung affine-permutation cover](./automorphism-tower-cyclic-permutation-cover-two-indecomposable-rungs.md) to a whole class of possible non-simple fixed terminals. This is a reduction of the pure tower question to a fixed-outside-control marked kernel tower, not a decision procedure for all such kernels.

Assume S is a complete nonabelian simple group of trivial multiplier, of non-PSL type, and use the [central-automorphism ring fence](https://github.com/eliottcassidy2000/math/blob/a3a8185d7a209a758791c82aa2eb1f84590d469f/research/hardy-mathieu-terminal-no-nilpotent-entry.md) proved in the earlier seminar, which rules out S as a normal simple factor of a central-automorphism group. Fix m, put P=S^m, and let K=P⋊H with H≤S_m solvable be a complete terminal. The previous affine example is of this form.

## 1. Every accepting precursor has the same intrinsic perfect core

Suppose A=Aut(G)=P⋊B with B solvable, where P is its characteristic perfect residual. Let I=Inn(G)⊴A. Then I∩P is normal in P, hence a product of a subset of the simple factors. The complementary product P_missing is normal in A: I∩P is A-normal, so the set of included coordinates and its complement are both invariant.

For s∈P_missing and i∈I, the commutator [i,s] belongs to I∩P, because P and I are normal. It also belongs to P_missing, because P_missing is A-normal. The intersection is trivial, so P_missing centralizes I. Thus if any factor were missing it would give a normal S-factor in C_A(I), the central-automorphism group. This is excluded by the quoted ring fence. Therefore P≤I.

Lift P through G→I. Its inverse image is a central extension of P by Z(G), with trivial multiplier because P is a direct product of perfect trivial-multiplier groups. It splits; the derived subgroup of the inverse image is the canonical copy of P, normal in G. Moreover G/P is solvable, being an extension of a subgroup of B by an abelian group. Hence the recovered copy of P is the perfect residual of G itself, intrinsically characteristic.

By induction backwards from the fixed terminal, **every finite seed and every intermediate stage that reaches K possesses this same characteristic P**, and the quotient remains solvable. Write that quotient as Q. Since Aut(P)=P⋊S_m and P is centerless, the conjugation action and quotient map identify G with the pullback over the outer action π:Q→S_m; this pullback is precisely P⋊_π Q. This is a consequence of the entire accepting tower condition, not a restriction to a hand-picked semidirect family.

## 2. The complete next-step rule, without an external reset

For such G=P⋊_π Q, with Q solvable, the next Aut is exactly P⋊_{π'} Q', where
```
Q'={(σ,β) ∈ N_(S_m)(π(Q)) × Aut(Q):
                       σ π(q) σ^(-1)=π(β(q)) for every q∈Q},
π'(σ,β)=σ.
```
Indeed restriction to the characteristic P and the quotient Q determines the action, since P is centerless; conversely every compatible pair acts. The inner part of the restriction to P supplies the semidirect P factor.

If G is an accepting precursor, Q' is solvable too by the preceding backwards theorem. Thus the same formula can be applied at all accepting rungs. This is an exact pure-Aut compiler reduction: no reconstruction of a new input group or choice of a subgroup has been inserted between consecutive steps.

The centralizer of P is the marked kernel kerπ, acting trivially on the perfect core. The next kernel is intrinsically the group of quotient automorphisms with unchanged π:
```
ker π' = { β∈Aut(Q): πβ=π }.
```
The original group's center is Z(Q)∩kerπ. In particular eventual centerlessness becomes eventual triviality of that central intersection; reaching the particular terminal K means Q≅H with π the displayed inclusion, up to the same coordinate conjugacy.

## 3. The outer-control register can change only finitely often

At every step the inner action of q∈Q gives the compatible pair (π(q),Inn_q), so the outer image is monotone:
```
π(Q) ≤ π'(Q') ≤ S_m.
```
Use coherent coordinates on the transported P (the construction itself names that perfect residual), rather than independently relabeling the factors at each step. Along an accepting tower the eventual outer image is a conjugate of the fixed H. The number of strict increases is at most floor(log₂ |H|), because each is a proper subgroup inclusion. Thus the finite permutation quotient becomes stationary after finitely many jumps. Any unbounded computation in this accepting class must occur in the evolution of the marked kernel and its interaction with the stationary quotient, **not** through unbounded external tournament-control resets.

There is a further restriction on an accepting seed: the kernel of its composite natural conjugation map to the terminal lies in an upper-central subgroup of the seed (the standard same-mark kernel induction used in the dihedral fence). Every element of C_G(P)=kerπ maps to the centralizer of P in the terminal. That centralizer is trivial because the terminal has faithful outer action and centerless P. Hence kerπ is contained in the finite hypercenter of G, and then in the hypercenter of Q by commuting with P. This is a necessary entrance condition on the marked-kernel compiler.

## 4. Three precise variants to pursue

1. **Bounded-socle terminal compiler:** fix S,m,H as above and ask whether the exact marked-kernel recurrence can encode a universal computation in hypercentral extensions of the finite permutation quotient. This is narrower than arbitrary finite groups but still genuinely ordinary Aut.
2. **Stationary outer quotient version:** require π(Q)=H from the start. The image cannot grow in an accepting run, so every transition is an internal kernel update. The next kernel is an actual restricted automorphism group, not an arbitrary external reset.
3. **Terminal-free centerlessness:** drop the fixed H target, retain only eventual triviality of Z(Q)∩kerπ. The above necessary hypercentral entrance then need not hold; this is a different, potentially more flexible halting reduction.

The closed kernel evolution is the precise counterpart of the old tournament two-tiling matrix: the finite outer group is the fixed set of named perspectives, while its common kernel retains the hidden state across all those perspectives. The Recamán history cannot be encoded by repeatedly resetting the quotient, because that quotient has a finite monotone budget. And the prior integral gluing step appears literally as the compatibility equation defining Q'. The simple-terminal case m=1 collapses to the known split countdown basins; m>1 introduces genuinely nonsplit kernel actions, including the affine example. No universality or full decidable-basin theorem is asserted for these new kernels.
