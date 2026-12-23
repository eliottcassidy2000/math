# Cycle 060 — singular degree versus number of summands: exact moment transition

Manifest 000060 (pinned crypto-notes archive; title only, not operational content). Pure diagonal-form arithmetic. Extends cycle 059's quadratic critical-chart recurrence to arbitrary pure powers. Roots: [homogeneous wheel lattices](https://github.com/eliottcassidy2000/math/commit/d00c38d0d245acecdf69abeb8701383558164f22), [projective cubic zero-phase counts](https://github.com/eliottcassidy2000/math/commit/6ff9cbb4ebeb70d5ccdaa652eb5489e31c17910b), [quartic returns](https://github.com/eliottcassidy2000/math/commit/47a1c8e5ed96381df7cfd42d9c23ce04067f2af2). The peer's independent local/global Pollock separation shows why this local threshold is not a global representation theorem.

Let p be any prime not dividing d>=2, A_i p-adic units, Q=sum_i A_i x_i^d in r>=1 variables. Normalize D_k(t)=p^{-(r-1)k} # {Q(x)=t mod p^k}; D_0=1. Put B_a=D_1(a)-1[a=0]p^{1-r}. For k>=d,
    D_k(t)=B_(t mod p)+1[p^d|t] p^{d-r} D_(k-d)(t/p^d).
Indeed every nonzero mod-p vector has unit derivative somewhere, giving B; the sole singular vector is zero, substitution x=p u gives the factor p^{d-r}. All finite initial levels k<d are bounded constants depending on coefficients mod p^d.

### Exact phase diagram
For r<d and any real moment order s>1, write M_s(k)=p^{-k} sum_t D_k(t)^s. Then
- M_s(k)=Theta(1) for s<d/(d-r);
- M_s(k)=Theta(k) at equality;
- M_s(k)=Theta(p^{[(d-r)s/d-1]k}) above equality.
Proof: group targets by j=min(floor(k/d),floor(v_p(t)/d)); each group has Haar volume O(p^{-dj}); recurrence bounds D_k=O(p^{(d-r)j}), including the terminal group. For lower bounds use disjoint shells t=p^{dj} u where u≡A_1 mod p. The final unit target has a nonsingular solution (1,0,...,0), so D≥p^{(d-r)j} D_1(A_1). Summing j through floor((k-1)/d) proves matching estimates. For subcritical order Jensen supplies lower bound 1. At s=infinity, log sup D_k=(1-r/d)k log p+O(1), via zero target and all input coordinates divisible by ceil(k/d).

For r=d, the same recurrence is additive. If B_0>0 (a nonzero mod-p zero exists), D_k(0)=B_0 floor(k/d)+O(1); otherwise all densities uniformly bounded. In either case every finite s>1 moment is bounded, since D_k(t)=O(1+j) and shell measure p^{-dj}. If B_0>0 the min-entropy loss is log k+O(1). Odd d with at least two equal coefficients has a nonzero zero (1,-1,0,...).

For r>d, D_k tends uniformly to a continuous density with error O(p^{-(r-d)floor(k/d)}). The recursion is contractive by p^{d-r}; truncating it proves the error, and the locally constant finite approximants prove continuity. All finite entropy moments and the maximum density are bounded. At p≡2 mod3 for d=3, cube is a permutation mod p, and at zero the recurrence has B_0=1-p^{1-r}. For r>3 the fixed-point density at zero equals (1-p^{1-r})/(1-p^{3-r})>1; at depths k=3j the exact difference is p^{(3-r)j} times (fixed-point minus1), so the convergence rate is sharp.

Therefore for pure cubes: one summand moment threshold 3/2, two summands threshold 3, three summands all finite moments but logarithmic max density, four summands uniform with depth rate p^{-k/3}. This is the ramified companion to the nondegenerate cubic's two/three transition. For d=4 the generic analogous threshold is four/five, but the borderline log depends precisely on nontrivial zero of the quartic form. Existence of such zeros is NOT assumed for arbitrary coefficients.

Finite replay: d=2..5, primes 2,3,5,7 with p not dividing d; modulo p^k, k<=4, r<=5; omit sizes where total count exceeds 2^52 (exact integer arithmetic). Direct cyclic convolution of power-map histogram, then exact count recurrence, 236 cases and 44,347 target cells, all agree. No source implementation read or used; no global Pollock or shtuka claim.
