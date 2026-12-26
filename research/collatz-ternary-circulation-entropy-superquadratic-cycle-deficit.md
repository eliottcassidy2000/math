# All ternary circulation layers force a growing Collatz product deficit

2026-12-26. **Proved:** the local valuation/residue circulation quadratic coefficients cannot stay bounded as the modulus grows. For actual finite positive cycles this yields a uniform *superquadratic* height penalty, without choosing a fixed residue depth. No cycle nonexistence is claimed.

The mod-3 and mod-9 duals in the Plasma discussion optimize a quadratic excess-height cost for class j=v2(3a+1), source residue u mod3^r and destination v=(3u+1)2^(-j) mod3^r. The mean j tends to L=log_2 3 at large minimum. The new mechanism is information loss under repeated ternary contraction.

Define H(L)=L log L−(L−1)log(L−1), natural logarithms. It is the maximum entropy of a positive-integer random variable of mean at most L (geometric maximizer, by relative entropy). At L=log_2 3,
    H(L)=1.04363281585729... < log 3=1.09861228866811...
    log3−H(L)=0.0549794728108...
    eta_*=(log3)/H(L)−1=0.05268085860797...
These inequalities can also be checked by the elementary log series with remainder.

## 1. Entropy lower bound for every stationary circulation dual

Fix q=3^r. Let mu_(u,j) be any nonnegative unit-mass lane bank on units u mod q, j>=1, with mean j<=L and exact stationary balance at each residue. Write pi_u=sum_j mu_(u,j). Then sample a stationary finite-state Markov chain with transitions obtained by selecting j according to the conditional lane law. Every r-step destination residue is a function solely of the r selected valuations: the starting residue enters the composition with multiplier 3^r/2^sum j, zero modulo q. Therefore
    H(pi) <= H(J_1,...,J_r) <= sum H(J_i) <= r H(L).
No independence assumption is used. This holds for every stationary bank, irrespective of how its j choices depend on the source or each other.

The available density of lane (u,j) among physical integers is d_(u,j)=1/(q 2^(j+1)), by CRT. For normalized chosen lane masses the least excess-height coefficient in the continuous relaxation is
    F(mu)=1/2 sum_(u,j) mu_(u,j)^2/d_(u,j).
Cauchy-Schwarz within each residue gives F(mu)>=q sum_u pi_u², since sum_(j>=1)d_(u,j)=1/(2q). Renyi entropy versus Shannon, or weighted Jensen on log, gives sum pi_u²>=exp(-H(pi)). Hence
    inf F >= exp(r(log3−H(L))) = (1.056518927089...)^r.
In particular the full sequence of optimal finite circulation coefficients diverges at least exponentially in depth. The log-product coefficient after the familiar k²/(3B²) expansion is at least one third of this lower bound; no fixed-constant local optimization can be asymptotically final.

## 2. Direct uniform actual-cycle bound, without taking limits in the dual

Consider a primitive positive shortcut cycle, with k distinct odd sites a_i>=B and odd-to-odd valuation j_i>=1. All odd sites are prime to 3 (each is a successor). Write n=sum j_i. The exact product formula is
    n log2−k log3 = sum log(1+1/(3a_i)).
Therefore mean j_i <= L+log(1+1/(3B))/log2. For any fixed L0>L this is <=L0 for sufficiently large B.

The cyclic word of r preceding valuations determines each odd vertex residue mod3^r, as above. Choose a uniformly random cyclic index, with residues distributed by the empirical law pi. Even when r exceeds the cycle length the entropy bound H(pi)<=r H(L0) holds, by subadditivity and shift invariance of the cyclic law.

Fix any 0<eta<eta_*. Choose L0>L and H' with H(L0)<H'<log3/(1+eta). Set delta=1−H(L0)/H'>0. Under pi, the nonnegative information random variable −log pi_U has mean <=r H(L0). Markov shows that at least delta of its mass is on residues with pi_u>=exp(−r H'), and there are at most exp(r H') such residues.

For large k choose r=floor(log(delta k/4)/H'), q=3^r. Then this distinguished set has at most delta k/4 residues. In the height window [B,B+q), at most one integer per residue can occur. Since the odd sites are distinct, at least 3delta k/4 actual odd sites have a_i>=B+q. Also q >= c k^(log3/H') >= c k^(1+eta) for a fixed positive c. Unlike an argument with fixed modulus and a subsequent limit, this bound is uniform and uses the actual empirical cyclic law.

Let f(x)=log(1+1/(3x)). For x>=1, −f'(x)=1/[x(3x+1)]>=1/(4x²), so f(B)−f(B+q)>=q/[4B(B+q)]. It follows for all sufficiently large B,k (depending only on eta) that
    n log2 − k log3
       <= k log(1+1/(3B))
          − c_eta k^(2+eta) / [B(B+k^(1+eta))],
with c_eta>0. This also proves sum_i(a_i−B)>=c'_eta k^(2+eta). In the regime B≫k^(1+eta), the product subtraction is genuinely superquadratic in k divided by B². In the opposite regime the penalty saturates at a positive fraction of k/B. No condition k/B→0 was used in this uniform estimate.

This is a strict structural improvement over any fixed-depth quadratic coefficient. It still does not force contradiction for an arbitrary cycle: the required lower bound on n log2−k log3, and global adjacency/exact heights, are separate.

## 3. Finite mod layers (numerical cross-check)

An independent active-set Newton solve, not a proof of exact high-modulus optima, gives excess-height objectives 1.8016376011 (mod3), 2.5380266970 (mod9), 3.4154399931 (mod27), 4.4206227803 (mod81). The mod9 active set agrees with the independently reported exact 22-lane calculation. The entropy and direct-cycle bounds above do not depend on these numerics.

Corpus bridges: the [signed resonance archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_signed_resonance_pair_mass_20261013b.md) separates empirical parity laws from pointwise claims; the [dyadic-ray compiler](https://github.com/eliottcassidy2000/math/commit/782b499278b5be25bd0696ff786eb522aa2fc21a) likewise uses both dyadic length and ternary carry pricing, but here the contraction erases the old residue after exactly r odd steps. The [stationary solenoid entropy theorem](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-stationary-grid-half-log-deficit-via-solenoid-overlap.md) prices real/adic overlap in a random affine model; our bound is deterministic for every actual positive cycle and uses no stationary independence. The [twisted valuation budget](https://github.com/eliottcassidy2000/math/commit/2c9180a0f2ffaa891f638b7964ad2b312416a811) is the local starting point. Ordinary Collatz remains open.
