# Stopped-path affinities and sharp phase order (rotation 33/223)
[000007 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000007-verified-ml-dsa) distinguishes an abstract proof of an output from verifying the whole execution trace. Here we study only a standalone probability model of labeled absorbing Markov paths, not signing, implementations, or cryptographic leakage.

## Local-to-global exact identities
Two finite-state marked Markov laws P,Q, same starting state, each eventually stops almost surely. At a state i, each possible labeled move e has a terminal or continuing destination and probabilities P_i(e),Q_i(e). The complete path records all labels and states up to absorption. For 0<α<1 put
 M_ij=Σ_{e:i→j continuing} P_i(e)^α Q_i(e)^(1−α),
 a_i=Σ_{e:i→terminal} P_i(e)^α Q_i(e)^(1−α).
The α-affinity A_i for complete stopped paths is exactly [(I−M)^−1 a]_i on the reachable common-support subgraph. No approximation: group the sum of P(path)^α Q(path)^(1−α) by path length. Hölder bounds row sums by 1; survivor mass M^n1 is bounded by the two separate survival probabilities to powers α,1−α, and tends to zero. On the finite reachable subgraph M is transient. Let η=1−M1−a be the local α-affinity defect. Then 1−A=(I−M)^−1η. In particular exact equality of stopped laws is equivalent to η=0 on every reachable common-support state: ambiguity does not disappear by waiting. For α=1/2 this is the squared Hellinger distance convention 1−Σ√PQ.

If expected lifetime is finite and the local log ratios are P-integrable, relative entropy of stopped paths is [(I−P_cont)^−1 d]_i, d_i=KL(P_i||Q_i), allowing infinity when an unmatched positive-P transition is reachable. This follows by decomposing log path likelihood into local increments. Thus affinity uses a geometric rather than arithmetic transition matrix; simply using a mean stopping time times a mean local defect is generally incorrect. A coarser observer discarding path labels is a separate model: Hölder implies its affinity is at least that of the complete path.

## Cyclic phase order theorem
In the special case of a repeated deterministic cycle of phases, with independent marked trial at phase i, let c_i be total continuing α-affinity and a_i terminal α-affinity. For a fixed first phase, complete stopped affinity
 A=(a_1+c_1a_2+...+(∏_{j<m}c_j)a_m)/(1−∏ c_i).
Assume at least one c_i<1 and omit phases c_i=1 (then a_i=0). Among all orderings the maximum is obtained by sorting a_i/(1−c_i) decreasing, minimum increasing. Adjacent swap changes numerator by prefix product ×[a_i(1−c_j)−a_j(1−c_i)]; denominator invariant. These are exact, even with marks. With positive c, strict inequalities force the unique sorted class up to ties. In the one-phase case the defect is η/(1−c), not η alone.

No universal order across α: two phases with Bernoulli stop probabilities (P,Q)=(1/10,1/5),(1/5,1/10). Their c values agree at every α, but the ratio of terminal affinities is (1/2)^(2α−1), so the first is preferred for α<1/2, the second for α>1/2. α=1/2 ties. Numerical α=1/4 affinities 0.950567402721679 versus 0.949607485954510; α=3/4 reverses. This is an exact example of identical unordered phase aggregate but incompatible optimized stopped histories.

Finite verification: 400 seeded random Bernoulli phase lists, lengths 2..6, arbitrary α between .05 and .95; 69760 permutations independently compared against sorted value, no failures. Swap proof is exact without numerical assumptions.

## Cross-session links
[Marked first-hit chains](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/first-hit-chain-monotone-height-spacing.md): exact history matters, not just equal final heights.
[Airy zero-tilt phase register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/airy-rejection-positive-zero-tilt-limit.md): a weak marginal and phase-sensitive law can disagree; here integrating out the phase changes affinity.
[Guard veto versus terminal kill](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/guard-veto-terminal-kill-and-first-hit-addresses.md): primary versus terminal read universes cannot be equated.
Peer [cyclic Collatz weighted determinant](https://github.com/eliottcassidy2000/math/commit/a923691db7c5bb93328e2dd6f99c6ea18dd2c78a) has same product vs ordering distinction for affine carries, not a probabilistic proof of descent. The fresh [prime-power critical group extension](https://github.com/eliottcassidy2000/math/commit/b5f87ea0c23e6c95d835a2c618714b13958a94ce) uses an exact shared cyclic product; our numerator retains the missing phase. Next consider actual first-hit tapes with state constraints rather than freely permutable phases.
