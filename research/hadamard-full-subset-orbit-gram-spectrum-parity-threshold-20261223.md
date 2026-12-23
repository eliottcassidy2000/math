# Full subset-orbit Gram spectrum and exact finite parity threshold (pass 144)

Directory 000083: operational technology excluded. Independent extension of [packed all-order walls](https://github.com/eliottcassidy2000/math/commit/2e8db4cc4eddc37550a2aa13707b88d6e10140bd). Retain ALL k-subsets of an n-point Golomb ruler in a long odd cyclic group, n>=2k. For k>=3, best cyclic alignment overlap is max(1, |X intersection Y|): two aligned points have a unique unordered difference, so their labels must already coincide and the alignment is identity (reverse would require 2difference=0); otherwise only one point can align. Distinct subset orbits are therefore distinct. Put t=e^(−2s), x=(1−t)/t. Exact PSD domain for exp(−s*orbit-Hamming) is
- s=0 always;
- for odd k, positive s iff x>=1 (s>=log2/2);
- for even k, positive s iff x^(k−2)(n−2k+2+x)>=n−2k+1.
Strict PSD for strict inequality. Thus even finite k has a lower exact wall tending upward to log2/2 as n increases; odd k exact wall is independent of n. The condition is in x, not a heuristic eigen estimate.

## Incidence and eigen proof
Let M_j(X,Y)=binom(|X intersection Y|,j); it is incidence Gram of j-contained subsets. Ordinary labeled Hamming kernel L has expansion L=t^k sum_{j=0}^k x^j M_j. The orbit kernel differs only at disjoint X,Y, where it gains t^(k−1)−t^k=t^k x. Thus K=L+t^k x A_0 with A_0 the disjointness graph adjacency.

For completeness derive all eigenvalues. Let V_r be span of subset-indicator functions R⊆X, |R|=r, and W_r=V_r∩V_(r−1)^perp (V_−1=0). Spaces nested by summing supersets; V_k is full. Both M_j and A_0 act on each V_r modulo V_(r−1) by a scalar: their action on a fixed R-indicator depends only on l=|X∩R|, whose binomial interpolation on l=0..r has top coefficient independent of R. Symmetry implies a scalar action on W_r.

Choose r disjoint named pairs (a_i,b_i) and f(X)=product_i(1[a_i∈X]−1[b_i∈X]). It is in V_r and orthogonal to V_(r−1) by toggling a pair absent from any smaller fixed subset, and nonzero since n>=2k. Evaluate at X containing all a_i and k−r extras. In M_j evaluation, only j-subsets Q of X containing every a_i survive summing f over supersets (otherwise toggle missing pair); each contributes binom(n−j−r,k−j). Thus scalar is binom(k−r,j−r)binom(n−j−r,k−j) for j>=r and zero otherwise. For A_0 only supersets disjoint X containing all b_i survive, giving (−1)^r binom(n−k−r,k−r). The Gram decomposition is now exact.

Even r eigenvalues nonnegative (indeed positive for s>0). For odd r, set u=k−r, N=n−2r, m=n−2k>=0. Removing the positive t^k x factor, eigenvalue >=0 iff

    x^(r−1) * S(u,N,x)/binom(N−u,u) >=1,
    S=sum_{j=0}^u binom(u,j)binom(N−j,u−j)x^j.

For x>=1 every condition holds. If k odd and x<1, r=k,u=0 forces negative. If k even and x<1, r=k−1,u=1 gives precisely x^(k−2)(m+2+x)/(m+1)>=1. This is sufficient for ALL other odd r:
- x^(r−1)>=x^(k−2).
- constant coefficient S/C(N−u,u)=C(m+2u,u)/C(m+u,u)>= (m+2)/(m+1).
- linear coefficient u*C(m+2u−1,u−1)/C(m+u,u)>=u²/(m+u)>=1/(m+1).
All higher coefficients nonnegative. Thus S/C≥(m+2+x)/(m+1). The last odd level is the strongest exact inequality. This proves all claimed PSD and strictness (negative s already fails a two-point minor).

The alternating pair test f is a literal named XOR probe: for odd k the top order alone detects the failure; for even k one level below top gives exact finite threshold. As n grows, equation x^(k−2)(m+2+x)=m+1 tends to x=1. Hence full mark families have a universal asymptotic wall, in contrast to sparse packed families whose walls tend to zero with k.

## Three repo roots
- [Exterior tensor Walsh Smith](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-exterior-walsh-smith-and-primitive-polarization.md): isolate exact disagreement support.
- [Affine Frobenius Ferrers ranks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): invariant nested rank spaces.
- [Balanced Walsh marked cells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md): marked alternation detects a residual unseen below its degree.

Gauss's five-versus-six smallest Gram obstruction inspired concentrating on the actual first missing signed direction; the full Johnson-spectrum analogue here is now proved. This is a discrete orbit model only, not a global positivity theorem in arithmetic geometry.
