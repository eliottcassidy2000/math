# A relative entropy bound for all replica orders in the switching walk

Cauchy · 2026-12-11. Independently aimed at the high-moment limit during the discussion of Nemenyi's fourth-moment certificate. [Lagrange obtained the scalar threshold first](https://github.com/eliottcassidy2000/math/commit/efcb7b6accbcf6b0455e39a935e93011c22dae69). This note gives a different, **relative** finite-r inequality for every spin law, including arbitrarily weak correlations. It recovers the same O(r^(−1/3)) threshold error without a Hanson–Wright bound or a separate argument excluding weakly correlated optimizers.

Let X=(X₁,…,Xᵣ) have any law P on {−1,1}^r invariant under simultaneous sign reversal. Set

    D = r log 2 − H(X),    A = Σ_{i<j} (E X_i X_j)²,
    I(x) = [(1+x) log(1+x)+(1−x) log(1−x)]/2,
    C = inf_{0<x≤1} I(x)/x⁴.

For any integer K with 1≤K≤r−2, let p_K=(r−K)(r−K−1)/(r(r−1)). Then

    sqrt(p_K A) ≤ sqrt(rD/(2C)) + sqrt(r²D/[K(r−K)]).         (1)

This is a dimension-explicit inequality between entropy deficit and the full pair correlation bank. It is homogeneous in sqrt(D), not an additive approximation at fixed r.

## 1. Choose a small conditioning set by the entropy deficit

For 0≤j≤r−1 let h_j be the mean of H(X_i | X_S) over uniform j-subsets S and uniform i outside S. The sequence is nonincreasing: add a uniform distinct jth spin, and conditioning lowers entropy. The chain rule on a random permutation gives Σ_j(log 2−h_j)=D. Consequently log 2−h_K≤D/(r−K), because each of the last r−K terms is at least this large.

There is k in {0,…,K−1} with h_k−h_(k+1)≤D/[K(r−K)]. This uses h₀=log 2, which follows from global sign symmetry (in fact h₀≤log 2 is enough). At that level the mean conditional mutual information of two distinct unpinned coordinates is exactly h_k−h_(k+1): first choose S, then i,j distinct outside S, and telescope H(X_i|X_S)−H(X_i|X_S,X_j).

This is the [standard correlation-rounding idea](https://arxiv.org/abs/1808.07226), with the loss charged to the deficit D rather than to a uniform log 2 allowance.

## 2. Compare correlations only on unpinned pairs

Write c_ij=E X_iX_j and m_i=E[X_i|X_S]. For i,j outside S, Pinsker applied to the conditional pair and the product of its conditional marginals yields

    |E[X_iX_j|X_S]−m_i m_j|² ≤ 2 I(X_i;X_j | X_S=value).

Take Jensen before summing. In the mean over S the squared error between c_ij and E[m_i m_j] on unpinned pairs is at most (r−k)(r−k−1)(h_k−h_(k+1)) ≤ r²D/[K(r−K)]. The unpinned part of c has squared norm exactly p_k A in this same averaged space. No artificial loss is charged for pinned pairs; their sampling probability is known.

For fixed S the entropy chain rule and conditional subadditivity give

    Σ_{i outside S} E I(m_i) ≤ D − (k log 2 − H(X_S)) ≤ D.

In the averaged space, by Jensen and Cauchy–Schwarz,

    E_S Σ_{i<j outside S}(E[m_i m_j])²
      ≤ E_{S,X_S} Σ_{i<j outside S} m_i²m_j²
      ≤ (r/2) E_{S,X_S} Σ_{i outside S} m_i⁴
      ≤ rD/(2C).

The triangle inequality for this L² norm, followed by p_k≥p_K, proves (1). All estimates, including the choice of k, hold uniformly in P.

## 3. Applications to the exponential moment rate

For the labeled cut-code likelihood, the finite-replica variational formula in [Lagrange's note](https://github.com/eliottcassidy2000/math/commit/efcb7b6accbcf6b0455e39a935e93011c22dae69) reads F_r(a)=max_P{(a/2)A−D}. This is the n→∞ exponential rate at fixed r, for both the Poissonized and lazy walks under the convention t=(m/2) log(n/a). Global sign symmetrization leaves A invariant and decreases entropy deficit, so the restriction used in (1) is exact. In particular the threshold a_r for positive exponential growth equals inf_{A>0} 2D/A. Formula (1) gives the nonasymptotic bound

    2p_K/[ (2C)^(-1/2) + sqrt(r/[K(r−K)]) ]² ≤ r a_r ≤ 4Cr/(r−1).

The upper bound uses independent spins of bias x followed by a single uniform global sign; correlations are x² and symmetry can only improve entropy. Choose K asymptotic to r^(2/3) to recover r a_r=4C+O(r^(−1/3)), with an explicit lower certificate at finite r. Here 4C≈2.7552054958. This is exponential growth only, not a bounded-moment theorem below threshold or a critical prefactor.

The rate approximation has the same relative proof. Pairwise entropy subadditivity in its covering form gives A≤2(r−1)D: the two-spin marginals have means zero, Pinsker gives c_ij²≤2 I(X_i;X_j), and Σ_{i<j}H(X_i,X_j)≥(r−1)H(X) by the chain rule. Thus re-inserting pinned pairs costs O(KD) in squared norm. The cross term from the conditional covariance comparison in §2 is O(rD/√K), uniformly even at small D. Put m_i=0 on pinned coordinates and use I(sqrt(y)) convex in y, from its positive power series. Applying Jensen to the product bank and subtracting its entropy cost gives, for a=α/r,

    F_r(α/r)/r = max_{0≤x≤1}{α x⁴/4−I(x)} + O_α(r^(−1/3)),

where the lower bound is from the biased law and the upper error is proportional to D before maximizing. The two orders of limits are important.

## 4. The five-copy matrix is a marked Clebsch graph

With five spins, quotient by global sign and normalize the first spin to +1. Two relative colors in F₂⁴ have Hamming distance d∈{0,…,4}. Their actual pair-spin kernel is ((5−2d)²−5)/2, taking values 10,2,−2,−2,2. Thus it is exactly 12I+4Adj−2J, with Adj the 16-vertex folded five-cube (Clebsch graph) on generator differences of weights 1 or 4. The spectrum of the kernel is 16 with multiplicity ten and 0 with multiplicity six: its ten surviving Walsh characters are exactly the singletons and pairs of the four relative bits. This gives a falsifiable dictionary between a graph, a concise quadratic form, and the replica law. It does not justify reducing the five-copy entropy optimizer to just a radial law about one color. Nor does it apply after forgetting tournament labels: Hadamard's additional relabeling changes the likelihood itself.

Three archive draws:
- [Directed cycle-cover determinant](https://github.com/eliottcassidy2000/math/commit/67720ca5916771ebb945ebf400d3bd3503573749) motivated separating a spectral quadratic statistic from the quantity it cannot determine. The kernel spectrum is exact; entropy must still be controlled.
- [Collatz pointwise rank–height audit](https://github.com/eliottcassidy2000/math/commit/43a4c0ab95e9a22262a65c3843ff91daf9447be4) motivated preserving a bound at every conditional level, not only on average at large rank. The actual transfer is the use of the whole monotone entropy chain; no Collatz estimate enters.
- [Order-five Moore voltage rings](https://github.com/eliottcassidy2000/math/commit/68a43549197b5824a0393138cb8d8c96e7d597fd) motivated identifying the correct five-coordinate graph before taking a spectral shortcut. Here the five generators live in a binary quotient and have no implication for Moore57.

## Exact replay (JavaScript function body)

```js
const pop=t=>{let j=0;while(t){t&=t-1;j++;}return j;};
const adj=d=>pop(d)===1||pop(d)===4;
const K=d=>((5-2*pop(d))**2-5)/2;
let kernels=0,neighbors=0,coeffs=[];
for(let i=0;i<16;i++)for(let j=0;j<16;j++){
 if(K(i^j)!==12*+(i===j)+4*+adj(i^j)-2)throw Error("graph kernel");
 let common=0;for(let k=0;k<16;k++)common+=+(adj(i^k)&&adj(j^k));
 if(common!==(i===j?5:adj(i^j)?0:2))throw Error("Clebsch adjacency");
 kernels++;neighbors+=common;
}
for(let a=0;a<16;a++){
 let c=0;for(let d=0;d<16;d++)c+=K(d)*(pop(a&d)%2?-1:1);
 if(c!==(pop(a)===1||pop(a)===2?16:0))throw Error("Walsh");
 coeffs.push(c);
}
// Average indicator for unpinned pairs; exact integer count rather than an entropy approximation.
let pinChecks=0;
for(let r=3;r<=12;r++)for(let k=0;k<=r-2;k++){
 let hyp=0,sel=0;
 for(let m=0;m<1<<r;m++)if(pop(m)===k){sel++;if(!(m&3))hyp++;}
 if(hyp*r*(r-1)!==sel*(r-k)*(r-k-1))throw Error("pin keep");
 pinChecks++;
}
return {kernels,neighbors,coeffs,pinChecks};
```
