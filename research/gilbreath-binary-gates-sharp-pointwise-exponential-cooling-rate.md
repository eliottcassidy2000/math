# Fair binary gates cool at the sharp pointwise exponential rate

Improve the [fair-gate cooling bound](./gilbreath-binary-gate-periodic-and-fair-cooling.md) by tracing the actual surviving height rather than lowering the maximum on an entire cone at a predetermined sequence of stages. Let b be independently fair initially, and let the entire nonnegative integer odd lane h be chosen *after seeing b*, subject to h≤M for fixed M≥2. At a named output site after T double steps,

    Pr(h(T,j)>1) ≤ 2^(−T) Σ_{d=0}^{M−2} binom(T,d) 4^d (T+1)^(d+1).

The terms with d>T are zero. The worst-case pointwise probability is at least 2^(−T), so its exponential rate is exactly log 2 per double step for every fixed M. In the exactly height-two model the probability is precisely 2^(−T) in the worst case. This result is about the gate model and not an assumption on the prime-2 wall.

## Trace the height rather than the global maximum

When the named output has height at least two, trace back along a parent of larger odd height (tie arbitrary) at each step. The heights along this path are nonincreasing forward. There are at most M−2 strict drops. At a no-drop step the selected parent already equals the output, at least two, and the other parent is no higher; the exact gated difference rule therefore forces gate zero (and other parent zero). This inference holds even if another part of the lane is higher.

Partition the path at its d strict drops. In each intervening no-drop run, the [path-independent zero-run lemma](./gilbreath-binary-lane-maximum-survival-zero-run.md) forces the full gate interval at the initial time of that run to vanish: the successive Pascal supports add an endpoint and force its binomial coefficient-one bit. Conversely such an interval makes every gate on every path through that fixed run to its endpoint zero. Thus for the necessary constraints we may choose a canonical route within each run, retaining only its length, its endpoint, and how many of its moves were to the right in backward time. There are no exponential multiplicities from internal route choices.

Fix a profile: strict-drop times, their left/right choices, and the net displacement in each no-drop run. Starting from j this determines all run endpoints and a fixed canonical full path. Along that fixed path the original-input support intervals for the gate at time t are nested, growing by one site whenever t increases. The newly added endpoint has coefficient one. Therefore the T gate linear forms on that fixed path are linearly independent over F₂, and the T−d prescribed zero forms are jointly fair even when the strict-drop gates are not prescribed. The probability is 2^(−T+d). There are at most binom(T,d)·2^d·(T+1)^(d+1) such profiles: the last factor bounds the possible net movements. Union bound proves the estimate, regardless of how h depended on the gates. For M=2 one need not enumerate endpoints: the single no-drop run gives one exact all-zero interval.

## Matching exponential lower rate and a moving-window corollary

The gate interval b(0,j+1),…,b(0,j+T) is all zero with probability 2^(−T). On that event the whole relevant odd cone is ungated. Put a single extreme height M at the initial left endpoint and zeros at the remaining sites. The ungated rule on {0,M} is XOR scaled by M; the endpoint coefficient of Pascal's triangle is one. Hence that fixed initial height choice survives at j on this event, giving the matching exponential lower rate.

For a union of at most exp(γT) named sites at time T, any γ<log 2 gives an exponentially decaying probability that some site is still hot, up to the displayed polynomial factor. This improves the exponent obtained by forcing each successive plateau to cool on the same predetermined timescale; it still makes no assertion that a prime-derived gate sequence is fair.
