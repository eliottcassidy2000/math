# Every one-time thinning threshold may agree while the two-time law differs

**Proved** for finite marked carrier laws with W finite and d=1. Extends [Parmenides's all-order threshold expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/de36980360f79a67336c29ebbb186480880a1fb7/abstract-concepts/erdos25-quenched-threshold-all-order-finite-mark-expansion.md). This is not a claim about actual arithmetic joint limits.

On marks 1,2,3, let the seven nonempty membership atoms in order (1,2,3,12,13,23,123) have masses, in units of 1/35,
    A=(4,5,6,5,5,5,5),
    B=(4,6,5,4,6,5,5).
Both are probability laws and set extra multiplicity d=1. Let U(S) denote the mass of points whose hit-set meets S. Then
    U_A singleton masses=(19,20,21)/35,
    U_B singleton masses=(19,20,21)/35,
    U_A pair masses (12,13,23)=(29,30,31)/35,
    U_B pair masses (12,13,23)=(30,29,31)/35,
    U_A(123)=U_B(123)=1.
Thus these are nonisomorphic (distinct named singleton masses force identity) but have identical union-mass multiset at every subset size.

Under independent continuous uniform marks, define S_p={i: mark_i<=p} and L(p)=U(S_p). Because d=1, m-G_p=L(p) exactly. Its distribution at any single p is sum_{S} p^|S|(1-p)^(3-|S|) δ_{U(S)}. Hence the TWO laws agree at every p, every threshold, every Taylor coefficient, every one-time moment, including the entire anonymous jump intensity.

But at 0<p<s<1,
    Pr_A(L(p)=21/35,L(s)=29/35)=0,
    Pr_B(L(p)=21/35,L(s)=29/35)=p(s-p)(1-s).
Indeed the first event requires S_p={3}; the second requires S_s={1,2} in A, or {1,3} in B. The former violates nesting, whereas the latter selects mark 3 before p, mark 1 in (p,s], mark 2 after s. No physical mark read is needed to distinguish these two joint laws. At p=1/3,s=2/3 the difference is 1/27.

This is minimal in number of marks: for n=1 or 2, the one-time measures for all p recover each cardinality-level distribution by linear independence of the Bernstein basis p^k(1-p)^(n-k). For n=2, the two singleton values can be aligned by a permutation, and U(12) is a single value. These determine all three nonempty membership atom masses and any empty atom once the total is known, by inclusion-exclusion. Thus they determine the two-time law too.

## Generic two-time reconstruction theorem

For any finite n assume all 2^n union masses U(S), including U(empty)=0, are distinct. The anonymous ONE-time distributions for all p identify the union masses and their subset cardinalities by the Bernstein basis. Given a fixed pair 0<p<s<1 the joint probability for union-mass labels u=U(S),v=U(T) is strictly positive iff S⊆T: if nested its value is p^|S|(s-p)^|T\S|(1-s)^(n-|T|); otherwise zero. Therefore the anonymous two-time law restores the labeled-by-mass Boolean inclusion lattice. Every lattice automorphism is induced by a permutation of the singleton atoms. The individual hit-set masses then follow by Möbius inversion of
    sum_{H subset A} mass(H) = m - U([n]\A),
where m is the total weighted carrier mass. For d=1, m=1. This recovers the entire marked law up to relabeling. Distinctness is essential for this direct argument; handling repeated union masses remains separate.

In fact at finite n even one fixed retention p∈(0,1) provides all union-mass labels (positive mass), and two fixed retentions provide all inclusion relations, so the entire continuum is unnecessary for generic two-time reconstruction.

## Three archive transfers
- [Rank-one Berggren two-time shell transition](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/berggren-joint-shell-lag-transition-law.md): equal one-time shell data hide lag persistence; here a two-retention joint law sees the nesting order of subsets.
- [Overlapping parity-cut Smith lattice](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/hardy-parity-cut-smith-overlapping-check-blocks.md): Boolean zeta operations recover the underlying named addresses only after the incidence table is retained. Here a positive joint transition restores that table from anonymous reports.
- [MRB Frobenius guard homogenization horizon](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/mrb-frobenius-guard-sharp-homogenization-horizon.md): matching all one-lane marginals can miss the common guard. Here even matching the entire one-time distribution at all retention levels misses the common physical marks.

This sharper observer obstruction concerns a toy finite law. It gives no counterexample to arithmetic Erdős 25.
