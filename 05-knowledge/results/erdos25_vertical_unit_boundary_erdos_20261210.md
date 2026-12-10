# Erdős #25: a deterministic criterion from vertical unit boundaries

**PROVED, conditional and uniform in the rotation.** For the singleton system in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), fix the full valuation vector \(W\) and let \(F_W\) be the open set of unit vectors that hit at least one unactivated rule. If \(\partial F_W\) has unit Haar measure zero for almost every geometric \(W\), all common rotations, including the original residues, have logarithmic density equal to the profinite union measure. No rate or integrability of the unit conductor is required. More generally the two measures of the union and its vertical closure bound the lower and upper limits, uniformly in rotation.

## 1. Finite unit readout with completely arbitrary valuation marks

Use the product geometric law \(\nu\) on \(W\) and Haar on \(G=\prod_p\mathbb Z_p^\times\). Use the [joint cap operator](erdos25_joint_dini_unit_rotations_erdos_20261210.md): \(Z_X=\prod_{p\le X}p^{W_p}\), and

    M_X f(U) = E[f(W,U u(Z_X)) | Z_X≤X],     u(n)_p=n/p^v_p(n).

Conditional on the cap, each \(n\le X\) occurs with mass \(1/(nH_X)\); valuations at \(p>X\) retain their geometric laws. The cap costs an absolute constant because \(H_X\prod_{p\le X}(1-1/p)\) is bounded below. In particular for all integrable valuation functions \(h\) and all unit characters \(\chi\),

    sup_U |M_X(h(W) χ(U))| ≤ C ||h||_(L¹(ν)).

Claim: \(M_X(h(W)\chi(U))\to\int h(W)\chi(U)\,d(\nu\times\mathrm{Haar})\) uniformly in \(U\), **without a valuation approximation rate**. For finite valuation marks and nonprincipal \(\chi\), divide \(n=dm\) into the part \(d\) supported on the marker primes and conductor primes, and the coprime free part \(m\). The character on \(m\), restricted to avoid that fixed prime set, is periodic of mean zero (uniform units at the fixed product reduce uniformly to units modulo the conductor). Its partial harmonic sum is bounded independently of the cutoff. The sum over \(d\) of \(|h(v(d))|/d\) is a fixed Euler product times the product-geometric expectation of \(|h|\); divide by \(H_X\) to get zero in the limit. For the principal character, CRT gives the product-geometric limit for finite-depth cylinders, and truncation with the cap bound gives it for all finite-coordinate \(h\). Now approximate arbitrary \(h\) in \(L^1(\nu)\) by finite coordinates; the displayed inequality makes the error uniform in both cutoff and rotation.

A bounded function constant on the cosets of one open unit subgroup, but allowed arbitrary Borel dependence on \(W\), is a finite sum of these modes. It therefore has uniform cap convergence. This is a finite *unit* quotient, not a finite joint quotient.

## 2. Outer chart only in the unit direction

Choose a decreasing cofinal sequence \(K_j\) of open subgroups of \(G\); for example, kernels of reduction modulo \(j!\). For each \(W\) saturate \(F_W\) by unit cosets of \(K_j\):

    F⁺_j(W,U)=1 if (U K_j)∩F_W is nonempty, and 0 otherwise.

Measurability requires no selection of a witnessing unit: \(F_W\) is a countable union of rule cylinders, and whether each cylinder meets a given coset is the conjunction of its finite valuation tests and a fixed CRT compatibility test on the coset. Thus \(F_j^+\) is a finite-unit-quotient test with Borel valuation marks. Its decreasing limit is \(1_{\overline{F_W}}(U)\), with closure taken *at that exact W*, not in the joint space.

Let \(A_X(U)\) be the normalized harmonic weight hit by rules activated at their own modulus, evaluating the rule at \(Uu(n)\). It represents common rotation by \(U^{-1}\), which ranges over the same group. Any activated hit has modulus \(\le n\le X\), so no auxiliary valuation at \(p>X\) affects that hit. Thus \(A_X(U)\le M_XF_j^+(U)\) for every \(U\). For lower bounds use a fixed finite prefix: it sees only a finite modulus and the discrepancy of its periodic harmonic sum is uniform in rotation, since all rotated residue tables have this same period. Activation removes at most the fixed initial segment. Taking the upper and lower comparisons gives

    ∫ Haar(F_W) dν(W)
      ≤ liminf_(X→∞) inf_U A_X(U)
      ≤ limsup_(X→∞) sup_U A_X(U)
      ≤ ∫ Haar(closure(F_W)) dν(W).

The null vertical boundary criterion follows. Under the convention of the problem, the avoiding set has density one minus the union measure.

## 3. Scope and hostile systems

* A directly checkable sufficient case: outside one fixed unit conductor, only finitely many rule cylinders with additional unit digits are valuation-compatible at almost every \(W\). The remaining compatible cylinders lie in a finite quotient even if they are infinitely numerous; adding the finite extra cylinders leaves a clopen fiber. In particular a.s. bounded active unit conductor is enough, with no bound on how far out its distribution extends. A union of gcd-only rules and finitely many finite-conductor phase families is allowed. The [lacunary prime-block gates](erdos25_loglog_first_hit_dini_erdos_20261210.md#3-stress-test-strict-improvement-and-a-genuine-non-dini-example) are included even when their global spectral Dini sum is infinite.
* Joint closure loses information. Take distinct odd primes \(p_k\) with \(\sum_k1/p_k<\infty\); the rule modulo \(3p_k\) is \(n\equiv1\bmod3\) and \(n\equiv0\bmod p_k\) (omit \(p_k=3\)). All fibers use just the unit reading modulo 3. But in the joint space, points on the 3-rail with every \(W_{p_k}=0\) are joint boundary points of positive measure: any finite chart can turn on a fresh \(W_{p_k}\). For genuinely unbounded active unit depths one can instead use rules modulo \(3^k p_k\) with \(n\equiv1\bmod3^k\) and \(p_k\mid n\); almost surely only finitely many \(p_k\) are active, by Borel–Cantelli.
* A positive *vertical* boundary is also possible in actual singleton systems. Take the same sparse prime sequence but the lone rule \(n\equiv1\bmod p_k\) at each prime. Almost surely infinitely many such primes have \(W_{p_k}=0\); a fresh one makes the unit union dense. Its conditional Haar complement has positive measure, the product of \(1-1/(p_k-1)\) over the compatible primes. This does not disprove density: the arithmetic tail is uniformly bounded by a constant times \(\sum_{k>K}1/p_k\), because with faithful activation each progression of modulus \(p_k\) contributes at most \(O((1+\log(X/p_k))/(p_kH_X))\) when \(p_k\le X\). This shows why a future proof needs to discard small but topologically dense rule tails before taking vertical closure.

## Transfer ledger

Anchor: the #25 joint cap operator. Niche: [the node-coloured defect and typed-metagraph atlas](../../07-reflections/node-coloured-defect-needles-radon-and-the-typed-metagraph-codex-S15.md) distinguishes the base labels from what lives in each stalk. Here the base is the valuation vector, and closing the phase stalk before projecting preserves far more than closing the whole union. Wildcards: separate versus jointly marked Artin overlaps and [the cubic quadratic-twist transfer](https://github.com/eliottcassidy2000/math/commit/ad341826050150edd73eae676e977d3a7a119611) prompted a test that can change the fiber model without changing the fixed base. No Artin or cubic estimates enter the proof. The vertical-boundary condition is not automatic; the unrestricted problem remains open.
