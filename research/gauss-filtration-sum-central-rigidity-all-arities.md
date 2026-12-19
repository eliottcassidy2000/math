# Rigidity and stability of the hidden central sum atom in every arity

Extend [Paley's simplex-tail rigidity for three and four inputs](https://github.com/eliottcassidy2000/math/commit/387ea6e9a8a80db89b7a2518cc0231b7d2830ec9). Let X_1,…,X_r∈[0,1), r≥3, with every (r−1)-tuple independently uniform, and set S=ΣX_i and T_i=S−X_i. At threshold c, the sharp upper bound for P(S=c) is α=P(c−1≤T_i≤c). The modular law given by X_r=(c−Σ_(i<r)X_i) mod 1 attains it and has all the required marginals.

**Theorem.** The maximizing law is unique for even r=2m at c=m, and for odd r=2m+1 at every c∈[m,m+1]. Moreover, writing ε=α−P(S=c), one can couple an arbitrary admissible nearly maximizing law with the modular law, keeping its first r−1 coordinates exactly, with
```
E dist_(R/Z)(X_r,X_r^*)² ≤ C_(r,c) ε .
```
In particular the torus mean distance is O(√ε); on [0,1) with ordinary rather than circular distance the mean distance is O(ε^(1/3)). These are stability bounds, not claims about an optimal exponent.

## The squared annihilator in the lower tail

Each band B_i={c−1≤T_i≤c} contains the event {S=c} up to null sets, and P(B_i∖{S=c})=ε. Let B be the union of these r exceptions. Off B and off {S=c}, the T_i are either all below the band or all above it: their pairwise differences have magnitude strictly less than 1. Write E={all T_i<c−1} and E_i={T_i<c−1}. Then E⊂E_i and E_i∖E⊂B. The reflected upper events obey the same statements.

Put d=c−1. Under the modular law the lower event has S in the list d,d−1,… of strictly positive entries. Indeed S≡c mod 1, and on this event T_r<d and S<T_r+1<c. If d=0 the event is empty. Otherwise the number of entries is ℓ=ceil(d). Define the nonnegative polynomial
```
P_d(s) = ∏_(0≤j<ℓ) (s−d+j)².
```
Whenever 2ℓ≤r−1, each monomial in P_d(S) omits at least one coordinate. For that monomial, replace the lower event E by E_i for an omitted coordinate i. Its integral changes by at most rε, since the monomial in [0,1)^r has size at most one. The integral on E_i is completely fixed by the proper marginal omitting i. In the modular law E_i=E up to null sets, and the polynomial vanishes there. Expanding into monomials therefore proves E[1_E P_d(S)]≤C_(r,c)ε.

The upper event is the same after reflection X_i↦1−X_i, with d replaced by r−1−c. Both degree inequalities hold on exactly the central thresholds claimed (the result makes no uniqueness assertion beyond them). This is why the simple conditional-variance proof at arities three and four continues in arbitrary dimension even when the tails have several levels.

## Decode, with noise

On [0,r] the squared distance to c+Z is bounded by a finite constant times P_d(s): at each root of P_d both functions vanish at least quadratically and elsewhere the nonzero polynomial is separated from zero off root neighborhoods. Apply the reflected estimate on the upper tail and use the trivial bound 1/4 on B, while the distance on {S=c} is zero. This proves E dist(S,c+Z)²≤C_(r,c)ε. Keep the first r−1 coordinates and generate X_r^* by the modular rule: the circular distance of the last coordinates is exactly dist(S,c+Z). At ε=0 this forces equality almost surely.

For the ordinary metric, if the circular distance is ≤η and X_r^* is at least η from both endpoints, the ordinary distance equals the circular one. The exceptional probability is at most 2η+Cε/η² by uniformity of X_r^* and Markov, so η=ε^(1/3) proves the stated bound (ε=0 follows directly).

This is for the measure-algebra rank model with exact independent proper marginals. It does not imply that general subspace filtrations associate or that different primes have a common comparison map.
