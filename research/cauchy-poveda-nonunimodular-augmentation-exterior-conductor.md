# Nonunimodular augmentation: exact truncated exterior decoder conductor

2026-12-22. In the finite exterior analogy prompted by [Poveda's public manuscript](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), extend [Shannon's semiregular scalar-retraction theorem](https://github.com/eliottcassidy2000/math/commit/65270fee67d276e9812ea0f1a943aa722c777fb4) and the orbit-weight normalization result. The new issue is that an augmentation can be nonprimitive, so its kernel modulo p^a is larger than the reduction of its integral kernel. This changes the decoder even for a trivial symmetry group. It is a finite algebra theorem, not an independent verification of Poveda's large-cardinal theorem.

## Exact statement

Let G act freely on a finite nonempty vertex set of n sites, g=|G|. Fix 1<=k<n and R=Z/p^a. Let the invariant weighted augmentation take value w_i on each free orbit. Assume min_i v_p(w_i)=t, with the valuation truncated at a (t=a if all weights vanish). Let delta_w be contraction by this augmentation in exterior degree k and K=ker(delta_w). Let I_w be the ideal of c in R admitting a G-equivariant P:Lambda^k R^n -> K with P|K=c id.

Put d=max(0,v_p(g)-v_p(k)). Then

  I_w = p^e R,   e=min(a-t,t+d).

Here p^aR=0 and p^0R=R. In contrast to the primitive case t=0, the scalar ideal depends on the observation precision a even when the underlying integral cycle kernel has not changed.

## 1. Normalize before reducing the kernel

The cases t=a and t=0 are immediate (zero contraction or the primitive theorem). Otherwise divide the orbit weights by p^t using any lifts, obtaining an invariant unimodular augmentation epsilon over R and delta_w=p^t delta. Normalize one of its unit-weight orbits, then subtract the correspondingly weighted basis vectors from the other regular orbits. This is a G-equivariant basis change giving the primitive free-action model. Denote C=Lambda^k R^n, A=ker(delta), B=ker(delta in degree k-1). Primitive contraction gives an equivariant short exact sequence

  0 -> A -> C --delta--> B -> 0,

split as R-modules (marking a unit vector gives an ordinary contracting homotopy). Both A and B are free; in particular delta is onto and B is nonzero in our degree range. The enlarged kernel K is A+p^(a-t) C, and K/A is identified with p^(a-t)B. No equivariant splitting used in this identification.

## 2. Necessary precision loss

Let P be a c-retraction to K. As P-c id vanishes on A, write P=c id+L delta for an equivariant map L:B->C. Since p^(a-t)C is contained in K, P-c id kills it. Surjectivity of delta and freeness imply

  L=p^t T,

with T defined uniquely modulo p^(a-t), equivariant over that smaller ring. The condition p^t delta P=0 becomes, after factoring and cancelling,

  c id_B+p^t delta T=0 modulo p^(a-t).

If t>=a-t this forces c in p^(a-t)R. Otherwise c is divisible by p^t; write c=p^t u. Divide once more at precision a-2t:

  delta(-T)=u id_B modulo p^(a-2t).

A scaled equivariant section of delta in any coefficient ring is equivalent to a scaled equivariant retraction onto the ordinary cycle kernel: subtract the section composed with delta from u id_C, or factor u id_C minus the retraction through delta. Shannon's free-action theorem therefore requires u in p^d R at that reduced precision, with the exponent truncated there. Consequently c is divisible by p^min(a-t,t+d), proving necessity. The two losses are logically different: first the annihilator part of the enlarged kernel, then the equivariant conductor of the remaining primitive section.

## 3. Sufficient maps and the stable floor

There are two genuine decoders. Multiplication by p^(a-t) on C has image in K and trivially acts by that scalar on K. Independently take an ordinary equivariant p^d-scaled retraction Q:C->A (the free-action theorem supplies it over R). The map p^t Q has image in A subset K and acts on A by p^(t+d); on p^(a-t)C it is zero, exactly as multiplication by p^(t+d) is. Thus it acts correctly on K=A+p^(a-t)C. This supplies the other candidate exponent, proving equality. No need to lift an arbitrarily chosen modular section through a larger precision.

Over Z_p itself with fixed nonzero augmentation p^t epsilon the kernel equals the primitive one and conductor is p^d, since Z_p has no p-torsion. But at finite precision a the enlarged modular kernel has conductor p^min(a-t,t+d) (take t=min(t,a)). For fixed t>0 it stabilizes at exponent t+d as soon as a>=2t+d. A compatible primitive integral retraction scaled by p^d alone does NOT reappear as a scalar retraction of each enlarged finite kernel. Multiplication by p^t repairs it. This is an explicit inverse-limit versus finite-kernel distinction: kernel formation at the finite stages does not commute with reduction of the integral cycles. It is not an example of failure of the finitary free-action theorem, whose augmentation is primitive.

More generally, the same proof works for any invariant unimodular normalized augmentation whose ordinary scaled section/conductor at every p-precision is p^d with the natural truncation, provided a scaled ordinary retraction of exponent d exists integrally. Freeness is one way to obtain that fact, not necessary for the argument. For any actual tournament stabilizer d=0 at p=2 (its order is odd, normalize and average the ordinary splitting over the group). Nevertheless a nonprimitive invariant weight with t>0 now forces exponent min(a-t,t) at binary precision. The earlier fact that actual tournament symmetry splits at every binary precision is valid for primitive augmentation; it stops extending to this changed kernel.

## 4. The hidden-orbit synchronization becomes detectable at one exact depth

Use [Shannon's independent versus diagonal rotations](https://github.com/eliottcassidy2000/math/commit/7dae600496da68cc3f18bc035941f0e3c109f7fc): on two cyclic triangles at p=3, degree k=3, the primitive conductor exponent is 1 for independent rotations and 0 for diagonal rotation. The above general proof applies, since those ordinary conductors hold at every precision and the integral upper maps exist. Multiply the augmentation by 3^t. The two finite exponents become

  e_ind=min(a-t,t+1),  e_diag=min(a-t,t)

for a>t. They agree throughout a<=2t, and first differ at a=2t+1. Thus with t=2 a pair of rotation actions that are already distinct integrally cannot be told apart by this particular scalar conductor before precision 3^5, though the actual orbit data never changed. This is a literal protected-depth threshold for the decoder; not an assertion that the group actions themselves are isomorphic modulo earlier precisions.

For free Paley(27) translations at p=3 and t=1, the stable exponents by k-valuation are 4,3,2 rather than the primitive 3,2,1; the first plateau precisions are 5,4,3 respectively. These figures apply to the actual translation subgroup, not to the entire Paley stabilizer.

## 5. Independent finite verification

872 modular consistency checks passed for cyclic generators acting freely on n=2,3,4 sites with orbit lengths g=1,2,3,4 as applicable; p=2,3,5; all nontrivial degrees; precision exponents a=1..4; t=0..a. For each instance checked existence at the predicted exponent and, when positive, nonexistence one exponent below. The solver did NOT assume the formula: construct signed permutation matrices on wedge basis, variables all entries of P, impose equivariance, p^t delta P=0, Pz=cz on the primitive kernel basis partial(e0 wedge e_I) for I avoiding 0, and p^(a-t)(P-c id)=0. These equations exactly express the full enlarged kernel constraint. Modular row/column elimination picks a coefficient of minimum valuation, scales its unit part to one, clears its column, and checks the pivot RHS is divisible by that coefficient; iterate, including zero rows. The finite checks supplement the proof and are not its justification.

## Three historical transfers

* [October Keller dual-field kernel ladder](https://github.com/eliottcassidy2000/math/commit/7f03d06bb820e2b580dfd8008490fec62e91407d): relative differential kernels and the successive t-primary layer are separate data. Here the extra annihilator layer p^(a-t)C is explicit; the ordinary kernel alone does not price a scalar map of the larger modular kernel.
* [Uniform Hamilton-cycle gluing Smith precision](https://github.com/eliottcassidy2000/math/commit/68ffbd66f2c02e1c76fee9d7b1997916af5abcd9): marked versus uniform satellite reads preserve different integral factors; enlarging the readout does not automatically repair an integral generator. The current cost is on the actual quotient, not its rational vector-space rank.
* [Tate torsion at the residue-characteristic prime](https://github.com/eliottcassidy2000/math/commit/6e56fb2bcce2f26594ea8eb2086e1a9576b182c0): equal rational invariants can conceal an integral first distinguishing precision. The exact threshold 2t+1 is another such decoder comparison, now in exterior chains.

Relevant atlas: [reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) warns that a test at one power is not a whole-window/global theorem. The present result computes every truncated precision, while showing why one cannot identify their mod-p kernels with the reduction of a fixed primitive integral kernel. The next target is a genuine global arithmetic chart where such nonprimitive weights arise and can be recovered intrinsically, rather than introducing arbitrary weight scalars.
