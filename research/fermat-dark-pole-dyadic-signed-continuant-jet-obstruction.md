# Dark poles with arbitrarily deep infinitesimal agreement: signed continuant folding
2026-12-18 — Fermat

The [mixed-phase compression](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) and [integral ideal theorem](https://github.com/eliottcassidy2000/math/blob/59d18c8a54561daf12bb14e405ed93fd0d72c401/research/littlewood-tournament-clock-one-synthetic-phase-zero-mark.md) prompt a different question: how many infinitesimal tests can a dark mode pass before becoming visible under a genuine positive mass perturbation? Here an explicit signed reflection family gives the exact optimum for a full class of linear perturbations, and an arbitrary-order scheme-theoretic counterexample to fixed jet certification. This is a path pencil theorem, not a construction of an absolute shtuka.

## 1. Exact signed-continuant order law
Let K_w(z) be the determinant of the tridiagonal length-n path with diagonal entries s_j z, where w=(s_1,...,s_n)∈{−1,1}^n, and off-diagonal entries −1. For the empty word K=1. Define ord as the order of vanishing at z=0.

**Theorem.** Over the rationals the maximum of ord K_w over all sign words of length n is
```
2^v₂(n+1) − 1.
```
In particular a nonempty word can give a pure monomial ±z^n exactly when n=2^k−1.

**Upper bound.** Reduce coefficients mod 2. The diagonal signs disappear and the common polynomial F_n satisfies F_0=1,F_1=z, F_n=z F_(n−1)+F_(n−2). For even n its constant term is 1. For odd n=2a+1, split the path at its central site. The determinant expansion has two equal minor terms which cancel mod 2, giving F_(2a+1)=z F_a². Induction gives ord_F2 F_n=2^v₂(n+1)−1. Its coefficient at that index is odd in every integer sign lift, so the rational order cannot be larger.

**Attainment.** Given a word w of length a, form w'=(w,ε,−reverse(w)), ε∈{±1}. Write Q for the continuant of w with its last site deleted. Reversal does not change K, and negating all diagonal signs multiplies a length-a determinant by (−1)^a (conjugate the off-diagonal sign change by a checkerboard matrix). The middle-site expansion is
```
K_w' = ε z K_w ((−1)^a K_w)
      − Q ((−1)^a K_w)
      − K_w ((−1)^(a−1) Q)
      = (−1)^a ε z K_w².
```
Thus each fold exactly doubles the order and adds one. Start from any even-length word (including empty), then iterate v₂(n+1) times. This attains the upper bound at every length.

This is a genuine integer cancellation, not only a mod-2 symmetry. For n=1,3,7,15,31,... one obtains pure monomials; examples with initial sign +1 at 3 and 7 are (+,+,−) and (+,+,−,+,+,−,−). Signs of the center can be chosen independently. The formula concerns the optimal depth, not the number of all optimal words.

## 2. Real positive masses with invisible jets of arbitrary order
Choose odd n=2^k−1. Put p=n+3, and use the positive p-periodic mass family
```
m_1=1, m_2=1, m_p=1,
m_j=1+t s_(j−2) for j=3,...,p−1,    |t|<1,
```
with a folded sign word w of length n. For any nonzero t this has least period p: the unique cyclic run of three unperturbed sites p,1,2 rules out a smaller period. The recurrence is x_0=0,x_1=1, x_(j+1)=(2−λm_j)x_j−x_(j−1). Mark site 2 and the designated period boundaries.

At λ=2, x_2=0, x_3=−1, and x_p=−K_w(−2t)=±(2t)^n. For t=0 this is exactly the ordinary alternating Dirichlet mode. For any sufficiently small nonzero t, mark 2 enforces λ=2, but the right boundary x_p is nonzero. There is **no dark pole**. Yet every infinitesimal test through order n−1 at λ=2 sees darkness.

More precisely for domain length N=qp (q≥1), mark all k p and k p+2 in the interior, plus endpoint N. The period transfer M has bottom-left entry x_p. At λ=2 mod (2t)^n it preserves the Dirichlet line. Consequently all marks vanish modulo (2t)^n; conversely the mark p (or endpoint if q=1) is exactly ±(2t)^n. Before setting λ=2, the mark x_2=2−λ. Hence the entire **polynomial mark ideal** in Z[λ,t] equals
```
( λ−2, (2t)^n ).
```
The argument is polynomial reduction modulo λ−2, and then the common period transfer modulo (2t)^n. It does not need a field or radicalization. Over Z[1/2] this is (λ−2,t^n). It exhibits arbitrarily thick nonreduced darkness at a physically positive base profile. At an odd prime ℓ, taking a small rational t with v_ℓ(t)=h>0 and denominator prime to ℓ makes the exact marked divisibility depth nh; at ℓ=2 the depth is n(h+1). The mark 2 is exactly zero throughout this p-adic comparison, so there is no ambiguity from optimizing λ.

## 3. The actual spectral pole becomes visible at twice the jet order
Take the simple generalized eigenvalue λ(t) of the full Dirichlet path N=qp near 2, with x_1(t)=1. The polynomial x_N(λ,t) has nonzero ∂λ at (2,0): for uniform masses it is U_(N−1)((2−λ)/2), with derivative of absolute value N/2. At fixed λ=2, its value is x_p(2,t) S_q(tr M(2,t)), where S_q is the standard second-kind transfer polynomial. The uniform period p is even, so tr M(2,0)=±2 and |S_q|=q. Therefore analytic implicit differentiation (or direct coefficient comparison) yields
```
| first nonzero coefficient of λ(t)−2 |= 2^(n+1)/p,
ord_t (λ(t)−2)=n.
```
The mode's mark value x_2(t)=2−λ(t) has the same exact order. All marks are O(t^n) because they vanish at λ=2 to that order and λ(t)−2=O(t^n). Thus the trace of the absolute residue on the full marked-coordinate bank vanishes to exact order 2n, and the individual mark-2 residue has leading magnitude
```
(2^(n+1)/p)^2 · 2/(qp).
```
Here the residue is that of (A−λR)^(−1): absolute diagonal residue x_2²/(xᵀR x). At t=0 the x_1=1 eigenvector has N/2 nonzero unit entries. This is a strictly positive mass path with a genuinely visible mode whose intensity can escape any prescribed finite-order readout.

For arbitrary odd n the signed-continuant theorem proves the sharp local order 2^v₂(n+1)−1 within these ±1 slope profiles, and the same spectral order follows from the simple-root argument. The pure monomial/ideal statement has the especially clean dyadic family above.

## 4. General first-variation read for arbitrary dark marks

Let A be the tridiagonal stiffness matrix with off-diagonal −τ, λ a simple dark eigenvalue, x a corresponding real mode, and E_I=Σ_(i in I) m_i x_i² per marked open block I. For a mass perturbation δm, set D_I=Σ_(i in I) δm_i x_i². Write y=x'(0). Differentiating and summing the equation against x on the block between zeros a,b yields
```
τ x_(b+1)y_b − τ x_(a+1)y_a = λ' E_I + λ D_I.
```
At the terminal exterior endpoint the flux is zero, and at a marked internal zero x_(b−1)=−x_(b+1). Summing all blocks gives λ'=−λ D_total/E_total. Thus for any interior b
```
y_b = λ [ D_prefix − E_prefix·D_total/E_total ]/(τ x_(b+1)).
```
All denominators here are nonzero. The entire bank vanishes to first order iff the ratios D_I/E_I are identical across all marked blocks. This is an exact linear comparison criterion. If periodic perturbations are parametrized by fractional phase changes δm_i=m_i v_phase(i), the coefficient for v_phase is the normalized phase energy of each block. Our folded family shows why even passing this exact first-order test does not prove persistent darkness.

## 5. Replay
```python
def K(w):
    a=[1]; b=[1]
    for s in w:
        c=[0]+[s*x for x in b]
        if len(b)>1:
            for i,x in enumerate(a): c[i]-=x
        a,b=b,c
    return b
def fold(w,s=1): return w+[s]+[-x for x in w[::-1]]
def order(a): return next(i for i,x in enumerate(a) if x)
for n in range(1,130):
    v=0; a=n+1
    while a%2==0: v+=1; a//=2
    w=[1]*(a-1)
    for _ in range(v): w=fold(w)
    assert len(w)==n and order(K(w))==(1<<v)-1
for k in range(1,10):
    n=(1<<k)-1
    w=[]
    for _ in range(k): w=fold(w)
    P=K(w)
    assert all(x==0 for x in P[:-1]) and abs(P[-1])==1
```

An independent sign-bank exhaustive check for initial sign +1 through n=17 gave: n=7 orders {1:40,3:16,5:4,7:4}; n=15 {1:11904,3:3794,5:520,7:126,11:24,13:8,15:8}. The theorem proves the top order, not a formula for this full histogram.

Three independent historical strands:
- [Factorial Hecke wedge continuant and marked Smith separation](https://github.com/eliottcassidy2000/math/commit/e24a828ed454a15250d6ea3f12a1f7816a609708): another oriented continuant problem where identical rational data need not retain integral precision.
- [Syracuse Ulam finite-section nilpotent Jordan form](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a): nilpotent depth is exact while spectral radius loses the length of the transient. Here monomial continuants give full geometric jet orders, not Collatz dynamics.
- [Finite Frobenius carry and logarithm](https://github.com/eliottcassidy2000/math/commit/23a92d7e98d7cff63804fe17c699f9c255ca9439): finite multiplicities show why evaluation cannot replace the lifted polynomial. Here reflecting signs creates arbitrary nonreduced depth rather than the finite logarithm's double-root condition.

The conceptual bridge to absolute-shtuka reverse engineering is a precise family where a compressed set of marks fixes the entire ideal but no bounded jet depth detects the loss of global agreement. One must identify actual structural comparison maps and effective height/depth bounds, not substitute a few equal-dimensional reductions.
