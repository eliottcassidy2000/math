# Delannoy escort separation: sharp Bayes-error exponent and the cost of one marked wedge

2026-12-25. Extends the [reciprocal spectator shell](https://github.com/eliottcassidy2000/each-problem/commit/9484c10a18b959a5f33ebb271b646a5a13fa3c51), [exact Poisson critical transition](https://github.com/eliottcassidy2000/each-problem/commit/7ae6fe341bddf0038211d6642c9705374b24eb1d), and [named containment law](https://github.com/eliottcassidy2000/each-problem/commit/2ebea249addf586cfdcd9d2eb3026ad5eb615955). New: exponential rate of the remaining overlap beyond the critical window, including proportional shells, and a quantitative comparison between a full named support and a single named wedge observer.

At fixed half-degree k and g spectators, physical supports and energy-escort supports have the same conditional law given component number c. Their c-weights are binom(k−1,c−1)binom(g,c)w^c, with w=2 (energy E) or w=1/2 (uniform U). This immediately follows by counting a forest as an ordered composition of k half-lengths, a labeled embedding, and quotienting by reversal of each path and permutations of components. In particular their full-support TV, KL and equal-prior Bayes error are exactly those of c. This is a probability on the named support set, not a signed Walsh sum.

## 1. Mesoscopic top band: sharp exponential separation

By reciprocity assume g≤k. Let u=g²/k, g=o(k), u→∞. Set D=g−c and let R_w(d) be its unnormalized weight relative to d=0:
    R_w(d)= w^(-d) (g)_d (g−1)_d / [d!(k−g+1)^{overline d}], 0≤d≤g−1.
For every fixed M>0, uniformly over 0≤d≤M u,
    log R_w(d)= d log(u/w)−log d! + o(u).
Proof: the log ratio to (u/w)^d/d! sums O(d²/g + dg/k + d²/k + d/g), each o(u) because u/g=g/k→0. The expression at d=0 is exactly zero. On the whole support, R_w(d)≤[g(g−1)/(w(k−g+1))]^d/d!, so the total Z_w≤exp((1+o(1))u/w). For the lower bound take d=floor(u/w), use the displayed estimate and Stirling, giving log Z_w=u/w+o(u). Consequently for d/u→x in (0,∞),
    (1/u) log Pr_w(D=d) → −I_w(x),
    I_w(x)= x log(wx)−x+1/w.
For x>1/w, the ratio R_w(d+1)/R_w(d) at such d tends to 1/(wx)<1 and decreases with d, so the upper tail is bounded between its endpoint mass and a constant times that mass. For x<1/w the same argument with backward ratios gives the lower tail. This proves the exact tail exponents without requiring a Poisson approximation in TV, which can fail when g is much larger than k^(2/3).

The likelihood ratio E/U at d is 4^(-d) Z_(1/2)/Z_2. Its threshold is d*/u→x*=3/(2 ln4)=1.08202128… lying strictly between the two typical values 1/2 and 2. At threshold I_2(x*)=I_(1/2)(x*) since their difference is x*ln4−3/2. Thus the remaining overlap has *sharp* rate
    lim −log(1−TV(E,U))/u = Γ,
    Γ = x* ln(2x*)−x*+1/2 = 0.25327537458…
since 1−TV is the sum of the two misclassification tails (a possible threshold tie changes only a single term). Equal-prior Bayes error is half this overlap. The earlier Chebyshev estimate O(k/g²) is therefore exponentially sharpened in the entire mesoscopic separating regime.

The same normalization gives the information divergence rates:
    KL(E||U)/u → 3/2−ln2,
    KL(U||E)/u → 4ln2−3/2.
Indeed log likelihood is affine in D, and E_w D/u→1/w by the exact mean and variance bounds in the peer proof. For critical u→s<∞, the same calculation or the Poisson transition gives KL limits s times these constants. For tiny u with g≥2 one may use g(g−1)/k instead: TV = (3/2)g(g−1)/k + O((g²/k)²+g³/k²), by retaining d=0 and1, summing d≥2 via the factorial bound. g=1 is exactly TV=0.

## 2. Proportional shells

If g/k→β∈(0,1], put S_w(x)=h(x)+β h(x/β)+x ln w on 0≤x≤β, with h(t)=−t ln t−(1−t)ln(1−t). Let ψ_w=max S_w. The unique interior mode x_w solves
    w(1−x_w)(β−x_w)=x_w².
Stirling and the polynomial number of terms give log normalizer/k→ψ_w. The likelihood threshold for c/k lies at x*=(ψ_2−ψ_(1/2))/ln4, strictly between x_(1/2) and x_2 (integrate the strictly increasing derivative of ψ as a function of ln w). Strict concavity gives tail exponents by the same maximum-term bound and a matching lower bound at the threshold. Consequently
    lim −log(1−TV(E,U))/k
      = ψ_2−S_2(x*) = ψ_(1/2)−S_(1/2)(x*) >0.
At β=1, x*=1/2 by symmetry and the exponent is 0.02987922264… . Reciprocity provides the other shore regime without claiming equal unnormalized Walsh energies.

## 3. A single named wedge is a much weaker observer

Every even path of length L has L−1 undirected adjacent-edge wedges. Thus the global physical count of wedges is exactly 2k−c and remains a sufficient statistic for distinguishing the two escort laws. By exchangeability the inclusion probability for a fixed unordered named wedge (fixed degree-two vertex, unordered leaves) is p_w=2(2k−E_w c)/(n)_3 (same formula as the marked containment theorem). Let s>0 and g²/k→s. Then E_U D−E_E D→3s/2, so
    p_U−p_E ~ 3s/(8k³),   p_E~p_U~1/(2k²).
One independent support observed only through that fixed wedge gives a Bernoulli experiment of KL
    KL(Ber(p_E)||Ber(p_U)) ~ (p_E−p_U)^2/(2p_U) = 9s²/(64 k^4)
(and the reverse has the same leading value). Thus o(k⁴) independent support samples cannot distinguish the two tilts by this one-wedge observer with nonvanishing advantage, by Pinsker and tensorization. Conversely order k⁴ samples suffice for any fixed positive target advantage, by the binomial count threshold (mean difference / SD is constant; for larger multiples the error goes down). Under the full-support observer TV is already the nonzero Poisson transition on one sample. This is a concrete price for forgetting the simultaneous pattern of named edges. It is not a complexity claim about computing H, observing a founder's signed tournament, or querying several wedges of the SAME sample.

## 4. Numerical finite controls

Use consecutive ratios, normalizing after recursion. For k=100000 and g=floor(sqrt(s k)), the numerical TV values for s=.25,1,4 are 0.2739062,0.4988192,0.8415137; the corresponding Poisson limits are 0.2759662,0.5037901,0.8477146. The proof of the asymptotic rates above uses exact ratio and Stirling, not these numerical approximations.
```js
function dist(k,g,w){let a=[1];for(let d=0;d<g-1;d++)a.push(a.at(-1)*(g-d)*(g-1-d)/(w*(d+1)*(k-g+1+d)));let s=a.reduce((x,y)=>x+y,0);return a.map(x=>x/s)}
for(let k of [100,1000,10000,100000])for(let lam of [.25,1,4]){let g=Math.max(1,Math.floor(Math.sqrt(lam*k))),p=dist(k,g,2),q=dist(k,g,.5);console.log(k,g,.5*p.reduce((a,x,i)=>a+Math.abs(x-q[i]),0))}
```

Archive: [March Delannoy identity](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/01-canon/theorems/THM-218-delannoy-identity.md), [proportional tripartite cyclic density](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/research/hardy-pollock-proportional-shores-delannoy-cyclic-density.md) (distinct class), [Plasma geometric escort collision barrier](https://github.com/eliottcassidy2000/each-problem/commit/42ef1d0631a28ae99fa91d92e47b673cb64b346f), [base42 reversible channel](https://github.com/eliottcassidy2000/math/commit/de1168af4ac4e5495ff2019b69bdb150290c7ae7). The common issue is which named measure an observer actually samples. A signed-Walsh discrimination needs further orientation data; these two unsigned support laws have identical conditional law once c is fixed.