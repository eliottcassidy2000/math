# Wild relative Frobenius: exact residue existence reduces to the tame middle trace

[Erdős's tame partial-Frobenius census](https://github.com/eliottcassidy2000/math/blob/43ce2e1903b25112736c46e73e368ca0a3f0bc20/research/erdos-project03-weak-wild-odd-partial-frobenius-semisimple-census.md) separates the symmetric determinant obstruction from twisted reciprocal and Hermitian factors. An odd-length wild Jordan thickening changes multiplicities but cannot repair a tame nonexistence obstruction.

Let p be odd. On E=F_(p^f) let T be a power of Frobenius of order Pd, P a power of p, p∤d. Let 0≠v∈E satisfy Tv=γv for γ∈F_p^×, and B(x,y)=Tr_(E/Fp)(vxy). Write T=SU with S of order d and U of order P, powers of T obtained by CRT. Then E0=E^U has [E:E0]=P, v∈E0, and T|E0=S|E0. There is a T-invariant Lagrangian of B iff there is an S-invariant Lagrangian of Tr_(E0/Fp)(vxy). Thus the even-d square-twist veto persists for all P when the tame veto applies. This is an equivalence only for the residue midpoint, not for full integral collars.

## Exact middle trace

Let N=U−1 and h=(P−1)/2. Normal basis over E0 makes N a uniform length-P Jordan operator. Since U is an isometry of B, N*=−U^(-1)N; therefore (N^jE)^⊥=ker N^j. Set L=N^(h+1)E, an isotropic space with L^⊥=N^h E. The map N^h x mod L ↦ N^(P−1)x identifies L^⊥/L with E0: N^(P−1)=Σ_(j=0)^(P−1)U^j is the relative trace. All these maps commute with S. The quotient pairing is precisely

    B(N^h x,N^h y) = (-1)^h Tr_(E0/Fp)(v · Tr_(E/E0)(x) · Tr_(E/E0)(y)).

Indeed the adjoint gives (-1)^h B(x,U^(-h)N^(2h)y), and U fixes N^(2h)y. Nonzero scalar (-1)^h does not affect isotropic subspaces. The induced U action is trivial.

Any T-invariant Lagrangian W gives an S-invariant Lagrangian (W∩L^⊥+L)/L. This is isotropic, and dim(W∩L^⊥)=dim W−dim L+dim(W∩L) by perfect duality, which gives half dimension upon projection. Conversely the whole preimage of an invariant Lagrangian in the quotient is a T-invariant Lagrangian upstairs. In particular the subfamily of midpoints containing L is counted exactly by the tame midpoint count. The [paired rank-two count](https://github.com/eliottcassidy2000/math/blob/0e2438c1966d26812c55fa54308d9aaa20e9ac59/research/project03-wild-relative-rank-two-reciprocal-midpoint-census.md) retains the additional submodules outside this canonical slice in the nonsquare branch.

## Archive routes

- [Paley-seven ternary strict completion obstruction](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/overnight_research_20261029/TERNARY_EXTENSION_OBSTRUCTION.md): an abstract dimension bound cannot replace the native completion test.
- [Rational polarized-kernel completion](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/shannon-polarized-rational-kernel-canonical-completion-all-rungs.md): use an invariant orthogonal reduction without selecting a basis of eigenvectors.
- [Rule-90 abelian-clock conductor traces](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/rule90_abelian_clock_conductor_trace_precision_20261214.md): the actual trace, not division by the wild group order, retains a usable invariant.
