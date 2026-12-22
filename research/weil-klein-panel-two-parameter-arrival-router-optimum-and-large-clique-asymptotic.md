# Klein panel: exact optimum allowing both shore renewals

December 22, 2026. Independently derived the crossing described in [Heraclitus's one-parameter arrival-bit optimum](https://github.com/eliottcassidy2000/math/blob/57b28cfd8fec68d1506022c9d8b59467bf4176ca/research/heraclitus-klein-panel-one-arrival-bit-exact-router-optimal-allocation.md). The new contribution is the **two-parameter** optimality proof: permit arbitrary one-tick renewal probabilities on BOTH shores, not just deterministic exit from B-arrival roles, and any split of the portal mass. The optimal split and gap remain unchanged. Also give an explicit quartic and the asymptotic correction when the inactive clique grows. This does not establish optimality against arbitrary lifts or nonuniform incidence routings.

## Physical local graph and family

Use [Neményi's marked Klein panel](https://github.com/eliottcassidy2000/math/blob/e5239ee93b3e89ef0d288bd8c42197e3a2f68818/research/nemenyi-star-independent-twist-rank11-klein-quadric-local-panel.md): B=4080 inactive clique vertices, A=15 portals, C=140 exterior vertices (35 K4 bundles), complete adjacency B-A, and C-A incidence with degrees 3 and28, respectively. The stationary mass of each original vertex is 1. Split each portal into B-arrival and C-arrival roles of respective masses f and 1−f, 0<f<1.

Write α=A/B=1/272, γ=A/C=3/28. Allow arbitrary balanced cross flow t, 0<=t<=min(f,1−f). Entry probabilities are a=αf from B to a uniformly chosen portal B-role, and c=γ(1−f) from C to a uniformly chosen one of its three C-roles. Other entry mass averages uniformly within B or the actual exterior K4 bundle. A B-role exits to C with probability u=t/f, otherwise back to uniform B. A C-role exits to B with probability v=t/(1−f), otherwise to its uniform 28 C-neighbors. All exits use an existing edge. Cross flux in either direction is At, all role influxes equal their chosen masses, and the original uniform marginal is preserved. At t=0 the chain is reducible and the gap zero.

This is the full incidence-uniform two-role one-tick family allowing both returns. It contains the prior one-parameter family t=f<=1/2 and the three-role construction after merging equivalent C-arrival roles.

## All eigenvalues

The four-constant quotient determinant for an eigenvalue λ is
    [λ²−(1−a)λ−a(1−u)] [λ²−(1−c)λ−c(1−v)] − acuv.
Use au=αt,cv=γt,γa+αc=αγ. Factor out λ−1. The remaining cubic is exactly
    p(λ;f,t)=(λ−1)(λ+a)(λ+c)+t[(α+γ)λ+αγ].

On the incidence modes, the point-line matrix N has NN^T=6I+J. The 14 nonconstant point modes and their exterior line vectors therefore have normalized squared singular value κ=6/(3·7)=2/7. B-arrival modes have no return from a nonconstant B vector because the B map averages uniformly. Each of those 14 triples has eigenvalues zero and the two roots of
    q(λ;f,t)=λ²−(1−c)λ−κ(c−γt).
The 20 line-kernel directions have eigenvalue 1−c; the 4,079 B contrast and 105 within-bundle contrasts are zero. Dimension check: 4+14·3+20+4079+105=4250. This is the entire lifted spectrum.

## Global optimization inside the two-parameter family

For λ in (.9,1), the cubic is strictly increasing in λ: its derivative is at least .9²−.1(2+α+γ)>0. At fixed λ, p increases with t. At maximum t=min(f,1−f), p as a function of f is strictly increasing to f=1/2 then strictly decreasing: the contribution of the first term has derivative (λ−1)[(α−γ)λ+αγ(1−2f)], with absolute value strictly smaller than (α+γ)λ+αγ, the magnitude of the other term's derivative. At λ=.9 the maximum p(.9;1/2,1/2)<0, and p(1)>0 for t>0. Thus there is a unique real macro root in (.9,1), and for fixed f it strictly decreases as t increases.

The positive q-root decreases with t as well. It is at least 1−c. The other two cubic roots cannot dominate the optimum at t=f: their product is negative, since p(0)=αγ f²>0, and their sum is 1−a−c−λmacro with absolute value bounded by .1+α+γ; their product magnitude is <αγ/(4*.9). Thus both are real and small in magnitude. The negative q-root also has small magnitude, bounded by κγ/(1−γ).

For f>1/2, 1−c>=1−γ/2=.94642857 already exceeds the achievable optimum below. For f<=1/2, both relevant lower bounds decrease with t, so **the global optimum of this family has t=f**, not a B renewal. Now the macro root decreases strictly in f up to 1/2 by the derivative result. The positive incidence root increases strictly in f, because
    q(λ;f,f)=λ²−(1−γ+γf)λ−κγ(1−2f)
has derivative in f equal γ(2κ−λ)<0 there. At f→0, macro→1 and incidence<1. At f=1/2 the macro root is below the incidence root. Their unique crossing is the exact optimum, with all complementary modes accounted for.

At the crossing put z=λ. The incidence equation gives
    f=(196 z²−175 z−6)/(21 z−12).
Substitution in the macro cubic and cancellation reduces to the quartic
    1654240 z⁴−2512076 z³+893779 z²+2136 z+36=0.
Its relevant root lies strictly between .945903915208 and .945903915209; the exact rational signs are negative and positive there. The recovered f lies near .487630976997. The optimal absolute gap is **.054096084791...**, nearly exactly twice the previously proved reversible uniform gap 847/31308 (ratio1.9995752). The two binding eigenspaces are one bulk macro mode and fourteen nonconstant point-line modes. In contrast f=1/2 has gap only .05357142857 because the point-line modes bind. The earlier Parmenides three-role constructive .053925 is also strictly improved.

## Growing inactive clique

Keep portal/exterior incidence fixed and enlarge the B clique, so α=A/B→0 at fixed γ and κ. Assume L=1−γ/2>2κ (true here). For α=0 and t=f, the macro polynomial after removing its zero factor is λ²−(1−γ+γ f)λ−γ(1−2f), while the physical polynomial has the last term κ times this. They meet at f=1/2, λ=L.

The implicit derivatives at that point are
    ∂_α λmacro=−1/(2L²),
    ∂_f λmacro=−γ(2−L)/L,
    ∂_f λphysical=γ(L−2κ)/L.
The nonzero derivative difference gives the unique nearby crossing. Thus for α small positive,
    f*=1/2−α/[4γ(1−κ)L]+O(α²),
    gap*=γ/2+α(L−2κ)/[4(1−κ)L²]+O(α²).
This shows structurally why a small exterior renewal is needed even when the bulk influx is tiny. The leading γ/2 is independent of the huge inactive-clique size; simultaneously the reversible three-shore Rayleigh upper tends to A/(A+4C)=γ/(γ+4). Thus the asymptotic lifted gap exceeds that reversible upper by factor (γ+4)/2, not exactly two. This is an upper-bound comparison for reversible walks, not a claim that their bound is always attained after arbitrary graph size changes.

## Three fresh historical routes

- [Sylow-line incidence Smith and Gram radical](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/05-knowledge/results/kaczynski_sylow_line_incidence_smith_and_gram_radical_20261212.md) distinguishes an incidence matrix from its Gram modes; the 14 complementary modes here actually bind the router optimum.
- [Balanced native product refresh congestion](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/05-knowledge/results/balanced_native_20261023/PRODUCT_FLOW.md) warns that optimizing aggregate route flux and optimizing spectral relaxation are different. Here the two-parameter comparison actually proves when maximal cross traffic is safe.
- [Metagraph window memory and hidden lines](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/05-knowledge/results/metagraph_window_memory_and_hidden_lines_20261207/README.md) keeps the retained arrival coordinate and the full zero-mode bookkeeping, rather than equating the unlifted and lifted clock.

## Rational sign controls

```js
const coeff=[36n,2136n,893779n,-2512076n,1654240n],D=1000000000000n;
function ev(x){let s=0n;for(let i=0;i<5;i++)s+=coeff[i]*x**BigInt(i)*D**BigInt(4-i);return s}
const l=945903915208n,h=l+1n;if(ev(l)>=0n||ev(h)<=0n)throw Error('bracket');
function allocation(n){return [196n*n*n-175n*n*D-6n*D*D,(21n*n-12n*D)*D]}
for(let z of [l,h]){let [a,b]=allocation(z);if(a<=0n||2n*a>=b)throw Error('allocation')}
```

The quartic root bracket is only a rounding certificate; the global two-parameter optimum is proved by monotonicity and the actual complementary incidence spectrum above. No statement about total-variation transient mixing, arbitrary directed lifts, or all rank-11 projections is implied.
