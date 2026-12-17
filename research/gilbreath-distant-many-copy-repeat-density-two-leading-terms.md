# Many distant copies: the repeat-density coefficient is m(log m − log log m) + O(m)

Extend the [two-angle distant-copy limit](https://github.com/eliottcassidy2000/math/blob/d25ccdccd1819ff763577486d5b4a5e1feac0800/research/gilbreath-equal-train-density-distant-block-product-limit.md) at the level of its **independent-translation model**. Fix a nonempty pattern H⊂Z, |H|=s, with min H=0. Draw one internal phase t and m independent uniform shifts v_i on the circle. The configuration is the union of all v_i+tH. Let G_m be its longest gap. Then
```
C_m(H) = ∫₁^(sm) −log P(G_m > 1/u) du
       = m log m − m log log m + O_H(m).
```
In particular the first two coefficients are independent of the number of marks per block. This is an asymptotic of the translation model, not a least-step estimate, not a statement with translating integers growing simultaneously with m, and not a prime occurrence.

## Lower bound

The union contains the m i.i.d. points v_i because 0∈H. The largest gap among those points exceeds v with probability at most m(1−v)^(m−1): union bound on which named point starts an empty arc of length v. Hence
```
−log P(G_m>1/u) ≥ (m−1)/u − log m.
```
Integrate from 1 to m/log m to get m log m−m log log m−O(m).

## Upper bound, three ranges

**1<u≤2.** Put δ=1−1/u. With probability at least c_H δ, the internal marks tH lie in an interval of length δ/4 starting at zero. Require all shifts in another interval of length δ/4 starting at zero. This forces an empty arc longer than 1/u, at probability at least c_H δ(δ/4)^m. The negative log integrates to O_H(m).

**2≤u≤U=4sm/log m.** Put η=1/log m. Asking that tH have diameter <η/u inside [0,η/u] costs probability at most in the denominator c_H η/u, in the sense that the event has probability ≥c_Hη/u. Independently, any *fixed* translation-free arc of length (1+η)/u then loses at most η/u when blocks are installed. Thus
```
P(G_m>1/u) ≥ (c_H η/u) [1−(1+η)/u]^m.
```
The log of the first factor integrates to O_H(m) since U=O_H(m/log m). For the second use −log(1−(1+η)/u)=(1+η)/u+O(u⁻²) uniformly (large m); the integral is m log m−m log log m+O_H(m).

**U≤u≤sm.** Fix any internal phase t. For a possible gap test arc of length 1/u, its forbidden set for a shift is the union of at most s arcs of length 1/u. There are Ω(u) grid test arcs for which these forbidden sets can be made pairwise disjoint by greedy selection: start with floor(u/2) uniformly spaced left endpoints. For each ordered pair of marks, overlap forces a candidate endpoint into a translated interval of length 2/u, so the conflict degree is O(s²). The condition that one of the chosen test arcs is empty implies G_m>1/u almost surely, since equality of such a gap to the prescribed length has probability zero here.

Each empty-arc event has probability at least (1−s/u)^m≥m^(-1/2) at large m. Distinct such events have nonpositive covariance: the forbidden sets are disjoint, and (1−a−b)^m≤(1−a)^m(1−b)^m. If Z counts empty test arcs, E Z≫_H u/√m and Var Z≤E Z. The second-moment bound gives P(Z>0)≥E Z/(1+E Z). Thus the final integral is O_H(√m log m), uniformly in the internal phase and hence also after averaging over it.

The mechanism is shared-phase gluing: the rare event tH nearly collapses costs only one phase probability, not one per block. The large-u range is different: disjoint *forbidden shift sets*, rather than disjoint physical gaps alone, provide the negative covariance.