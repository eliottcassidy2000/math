# The full common-kernel completion has a decreasing marginal defect

[The one-stack test](https://github.com/eliottcassidy2000/math/blob/d5951ba545f97f80679d75f18ad4e2da452723de/research/hadamard-bsd-common-kernel-jet-stability-stack-test.md) decides if a given kernel preserves its marked shift. If it fails, the same idea gives the unique minimum stable repair and its entire finite defect profile.

Let A=(R/q^D)^n for a DVR R, T:A→A satisfy T^t=0, and G be the named test map. Set K_(−1)=A and K_j=intersection_(i=0..j) ker(GT^i). Put C_j=GT^j(K_(j−1)), so C_0=im G. Then

    C_0 ⊇ C_1 ⊇ ... ⊇ C_(t−1) ⊇ C_t=0

as actual submodules of the *same* output module: T(K_j)⊆K_(j−1), hence GT^(j+1)(K_j)⊆GT^j(K_(j−1)). Also C_j ≅ K_(j−1)/K_j. The increment in Smith image length on appending the j-th new test is exactly length C_j, so the increments are nonincreasing. If one increment vanishes they all vanish thereafter, and the current kernel is already stable. Thus the first failure can be followed by a diminishing correction, never a hidden rebound at higher shifts. A named inclusion of modules is stronger information than a comparison of separate lengths.

The eventual kernel K_(t−1) is the largest T-stable submodule of ker G. It is stable because T^t=0, and every stable submodule of ker G lies in every K_j. Therefore a linear test stack containing G and enforcing stability must eliminate at least length(ker G / K_(t−1)) additional digits, and the stack of iterates attains this. Removing tests after the first plateau does not alter it. For a *single* returning unit U instead of all shifts, use iterates of U−I when this is nilpotent; the resulting completion can be larger as a kernel, because stability under that unit need not imply T-stability.

All nonincreasing field-level marginal profiles are possible without geometric restrictions. For an integer list c_0≥...≥c_(t−1)≥0 let c_t=0 and take c_(a−1)−c_a independent Jordan chains of length a for each a=1,…,t. Take G to read the lowest vector of each chain into its own output coordinate, with T shifting toward that vector. The j-th new test reads exactly one previously unread vector in each chain of length >j, hence dim C_j=c_j. This shows that the monotonic constraint alone gives no better universal bound for arbitrary named test maps. Additional ordinary or geometric identifications are substantive.

This is the same “keep only what later operations can read” distinction as the earlier AMM Boolean hidden-bit model, here with a canonical linear quotient and a finite stopping rule. It is a local algebra statement, not a construction of the BSD mixed-family tests.
