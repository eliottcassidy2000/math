# L302 off-diagonal offset correlations: dyadic slope-intercept invariant and generic-shift martingale

Credit [Hadamard's exact nonreturn correction](https://app.slack.com/archives/C0CR5PHT4LR/p1798350550929739) and the [critical L² obstruction](https://github.com/eliottcassidy2000/math/commit/d1a8f9795b02d94e7fae897529c82fe1597c66c9). The input is actual Syracuse branch stationarity and Tao's fine-scale offset theorem; no new whole-affine mixing implied.

Let f_d be the lifted 3-adic residue density, f its L¹ limit and S(y)=4y+1. For a dyadic affine relation R′=2^a R+b with a∈Z, b∈Z[1/2], put
`C_d(a,b)=∫ f_d(x) f_d(2^a x+b) dx.`
The critical diagonal is (0,0). The off-diagonal feeding the L² increment is (2j,(4^j−1)/3), j≥1. All Haar measures normalized.

## 1. Literal inverse pair dynamics

Expand the two density factors and substitute x=(1+3u)/2^g in the first. A second inverse branch h is admissible iff the constant
`b′=(2^(a+h−g)+2^h b−1)/3`
is 3-adically integral. In that case it is again dyadic rational, and the new slope exponent is a′=a+h−g. The exact finite transfer is
`C_d(a,b)=3 Σ_(g,h≥1 admissible)2^(−g−h) C_(d−1)(a′,b′), C_0=1.`
The coefficient 3 is the 3-adic Jacobian after changing variables. No independence of the two actual offsets after observing their joint relation is asserted.

**Invariant.** Starting from any of the specified S^j states:
- if a≠0, v₂(b)=min(a,0);
- if a=0, b is a nonzero integer with v₂(b)≥0.
The latter has v₂≥1 on entry from a≠0.

Proof: each initial state has a>0 and odd b. Under any admissible transition, if a′<0 the term 2^a′ uniquely has least dyadic valuation: h+v₂(b)>a′, using a′=a+h−g when a<0, or h+v₂(b)≥h>0 otherwise. Thus v₂(b′)=a′. If a′>0 the term −1 uniquely has least valuation because both other terms are even (when a<0, h+a=a′+g>0). If a′=0 the first term cancels −1 and b′=2^h b/3 remains nonzero with integral dyadic valuation, positive on entry. Division by the odd number3 does not affect v₂. This direct local invariant proves exact pure-scaling/nonzero-intercept separation, without any terminal alignment of two valuation words.

At slope a=0, matching g=h keeps slope zero and sends b→2^h b/3. It is possible exactly when v₃(b)≥1. Each such step consumes one v₃ digit, and the total weight over all matching choices is 3Σ_g4^−g=1. Hence every consecutive neutral episode at zero slope has length at most its entering v₃(b), after which it must take a nonmatching transition. Its b cannot be zero. The remaining difficulty is to control returns and their entering v₃(b), not the neutral diagonal itself. This does not bound C_d for fixed j; near-returns mod3^m can still occur.

Numerical recurrence readout through d=13: for j=1,2,3,4,5,6,7,8 the correlations C_d(S^j) at d=6 are .71439359,.48252028,1.24565203,.86981071,.76255168,1.38560306,.42325460,.75050000; at d=13 they are .72692094,.47328163,1.23703133,.86007177,.76533697,1.37131976,.42786014,.75052658. These floating controls are not convergence or boundedness proofs.

## 2. Generic 3-adic shifts have a true correlation limit

The map ψ(z)=(4^z−1)/3 from Z₃ to Z₃ is a compatible bijection on each finite 3-power residue level and preserves Haar, by LTE v₃(4^k−1)=1+v₃(k). It sends translation z→z+1 to S. Define u(z)=f(ψ(z)), u_d=f_d∘ψ=E[u|z mod3^d]. Then
`C_d(j)=∫u_d(z)u_d(z+j)dz`
is the lifted autocorrelation on the additive compact group, rather than a new independence law. The limiting function C(j)=∫u(z)u(z+j)dz is L¹ in j by Fubini, has mean one, and is nonnegative. On each quotient C_d is exactly E[C|j mod3^d]: average translations inside the congruence class and use conditional projection (equivalently convolution with the subgroup Haar probability). In particular,
`3^(−(d−m)) Σ_(k=0)^(3^(d−m)−1) C_d(j+3^m k)=C_m(j).`
Exact full-period mean is one for every d. Since f_d→f in L¹ at superpolynomial rate from Tao, convolution gives ||C_d−C||₁≤2||f_d−f||₁, and martingale convergence gives a finite limit at Haar-a.e. j∈Z₃. The origin j=0 is exceptional since C_d(0)=E_d≥cd. Fixed nonzero integer j may still belong to the exceptional null set. In particular one cannot replace the exponentially weighted sum at named j=1,2,... in the L² recurrence by the generic mean one.

A useful uniform LOWER bound follows from f>0 a.e. on 3-adic units, proved in the previous note. Every S^j (also for 3-adic j) permutes the three residue shores, so the two unit supports intersect in Haar mass at least1/3. Choose ε>0 so the set of units with f<ε has mass<1/12. Removing it and its shifted copy leaves mass>1/6, giving C(j)≥ε²/6 for every j (allow infinity). The same uniform positive lower bound with a smaller constant holds for sufficiently large finite C_d via L¹ approximation. This strengthens the linear L² lower bound but gives no upper integration beyond the generic-shift theorem.

The generic-shift theorem prices a named odometer register separately from the specific integer shifts feeding the stationary branch overlaps. The gap to proving L^p for some 1<p<2 remains a fixed-arithmetic-shift problem, not solved by superpolynomial L¹ smoothing or the nonreturn invariant.