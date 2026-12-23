# Sharp entropy envelopes from two posterior moments (crypto-notes 133, rotation 14)

## Input and scope

[Source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000133-statistical-difference-in-szk/README.md) contrasts total variation, information, and the information after a noisy binary label. This note isolates a stand-alone probability question; it does not establish, implement or optimize an SZK protocol or assess the source's formal proof.

Let P,Q be probability distributions on a finite alphabet, M=(P+Q)/2, and let X=|P-Q|/(P+Q), ignoring zero-mass entries. Expectations are under M. Define m=E X=TV(P,Q), v=E X². Then m²≤v≤m. The information in the outcome about a fair binary label selecting P or Q is E φ(X) nats where

 φ(x)=((1+x)log(1+x)+(1−x)log(1−x))/2.

After independent symmetric label noise of correlation t, 0<t≤1, this becomes E φ(tX). Thus m is the first absolute posterior moment, v the second, information an even series of all higher moments.

## Sharp simultaneous two-moment frontier

For 0<m<1, set b=v/m, a=(m−v)/(1−m), w=m²/v, u=(m−a)/(1−a). Let L put mass w at b and 1−w at zero. Let U put mass u at 1 and 1−u at a. Both have exactly mean m and second moment v.

**Theorem.** For every f continuous on [0,1], three times differentiable on (0,1) with f'''≥0, assuming a derivative at the interior interpolation nodes when not degenerate,

 w f(b)+(1−w) f(0) ≤ E f(X) ≤ (1−u) f(a)+u f(1).

If f''' strictly positive on (0,1), equality in each nondegenerate case forces the corresponding support. At v=m² both laws reduce to point mass m; at v=m both reduce to the Bernoulli law on {0,1}. The remaining m=0 or 1 cases are point masses.

**Proof.** For m²<v<m, both a,b are interior, with 0<a<m<b<1. Let p be the degree-two polynomial interpolating f(0), f(b), f'(b). The Hermite error at x not 0,b is f'''(ξ)x(x−b)²/6≥0 (generalized Rolle, valid at the continuous endpoint). Similarly interpolate f(a), f'(a), f(1), obtaining q with error f'''(ξ)(x−a)²(x−1)/6≤0. E p and E q depend only on 1,m,v, so evaluate respectively in L and U where they equal E f. Strict derivative gives strict inequalities off nodes. This also proves the same two laws extremize every function in the cone, not merely one chosen entropy.

Every law of X is realized by a finite symmetric pair P,Q: for each atom x with probability π introduce outcomes (x,+),(x,−), set P(x,±)=π(1±x)/2, Q(x,±)=π(1∓x)/2. These sum to one and induce the chosen bias law. Therefore sharpness is not lost by requiring normalized probability pairs.

Apply the theorem to f(x)=φ(tx), since φ'''(x)=2x/(1−x²)². The exact lower and upper information envelopes, at **every noise correlation simultaneously**, are wφ(tb) and (1−u)φ(ta)+uφ(t). The same extremes apply to

 F_t(x)=φ(x)−t^(−2)φ(tx),  0<t<1,

because its third derivative is 2x[(1−x²)^(−2)−t²(1−t²x²)^(−2)]>0. This subtracts the entire quadratic term, retaining only the higher even moments. Indeed φ(x)=Σ_{k≥1} x^(2k)/(2k(2k−1)), so F_t starts with (1−t²)x⁴/12. More generally φ(x)−cφ(tx) is in the cone for 0≤c≤t^(−4), because φ'''(x)/[t³φ'''(tx)]≥t^(−4). If c>t^(−4), the third derivative is negative for sufficiently small positive x, so this universal cone argument no longer applies (not a claim that all alternative bounds fail).

## Example and checks

At m=1/2, v=1/3 the extremizers have b=2/3,w=3/4 and a=1/3,u=1/4. Thus the same two moments permit information between (3/4)φ(2/3) and (3/4)φ(1/3)+(1/4)log2, and these exact endpoints persist after every t-scaling. Fixing TV and the quadratic posterior budget does not preserve information, even under every independent label-noise level.

Numerical replay: all sorted triples of grid sites {0,0.1,…,1}, weights multiples of 1/8 summing to 1, excluding degenerate parameters, tested for t=1/4,1/2,3/4,1 and both functions above. 86,240 comparisons, maximal endpoint discrepancy 8.8e−16 (roundoff). The proof, not the floating-point checks, establishes the continuum statement.

## Historical joins

* [Collatz two-read parity compression](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/collatz_parity_READOUT_bayes_gain_not_mutual_information_20261210.md): exact optimal guessing does not imply information preservation. The new theorem prices how much freedom remains when the *second* moment is also retained; applying it to particular channels requires computing their actual posterior moments.
* [Capped thinning switch for Erdős #422](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/heraclitus-erdos422-capped-thinning-sharp-switch.md): a signed interpolant and extremal support certify discrete omission probabilities. Here the interval endpoints and tangent node replace the discrete factorial-moment support.
* [THM-1775 moment-nullcone template](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/01-canon/theorems/THM-1775-the-moment-nullcone-template.md): one scalar power series tracks an infinite family of moments. The extreme bias laws have only one or two nonzero nodes, so their higher-moment generating functions are rational with at most two simple poles. This is a concrete finite-support dual certificate, not a transfer of a tournament nullcone theorem.
* Peer [sharp variance frontier for −log X](https://github.com/eliottcassidy2000/math/commit/18b7129e1d092a86d4018006b1d2f7b2b89b79f8): one-sided Hermite support there gives a minimum for a negative third derivative. Reversing the derivative sign identifies both complementary endpoint laws here, uniformly in noise. The peer result and this one are the same interpolation principle, on different observables.

No claim on Collatz, #422, or any other open conjecture follows solely from this scalar theorem.
