# The selfpaired Smith peel is an exact tilted nullity chain

[Riemann's selfpaired random-matrix limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797949431236219) now has a uniform finite-depth path version. Fix residue size q, symmetric split or Hermitian split, rank 2m and P=2h+1. Starting M_0=m, replace M_i by the nullity of an independent uniform M_i-square matrix over F_q. Put c_j=∏_(i≤j)(1−q^(-i)), c_0=1.

**Exact sampler.** The complete sequence of residual half-ranks in the h hyperbolic peels is distributed as (M_0,…,M_h) tilted by c_(M_h). The unweighted census is exactly
    C_(2h+1)(2m) = I_m(2m) q^(h m²) E[c_(M_h)] / c_m.
Thus the entire unweighted path, not merely the initial defect, is within O_q(q^(-h)) TV of the unconditioned chain uniformly in m. The same error holds for the physical linear-block tilt q^(2M_1), if that first-step size bias is included in both laws. Here the separate trace/character factors are not part of the sampler.

## Exact path law

Normalize the [peeling recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a912e90a60eb54db7ce05cc0e9bf3ba195e621da/research/heraclitus-project03-odd-wild-relative-selfpaired-chain-full-census.md) by I_m q^(h m²). Its one-step weight from m to s is G(m,s)=[m choose s]_q q^(-ms), and the normalized initial value at h=0 is 1 for all m. The finite-field nullity probability is P(m,s)=G(m,s)c_m/c_s by rank counting (choose kernel, then an injection on the quotient). Multiplying along paths telescopes the c factors exactly. Therefore sample the nullity chain and accept the path with probability c_(M_h). The factor q^(2M_1) changes only the first step, aside from overall deterministic powers in the boundary formula.

## Uniform bound

For g(j)=q^j−1, counting nonzero vectors killed by a uniform j-square matrix gives E[g(M_(i+1)) | M_i=j]=1−q^(-j)≤ q^(-1)g(j). The first-step expectation is at most 1 regardless of m. For h≥1 it follows that Pr(M_h>0)≤ q^(1−h)/(q−1). Hence 1−E c_(M_h)≤ that bound, and the rejection sampler couples the two path laws with TV no greater than the rejection probability. At m=1 the exact rejection probability is q^(-(h+1)), so the uniform exponential base is sharp.

For the physical weighted first step, E[q^(2M_1)g(M_1)]≤E[q^(3M_1)] is uniformly bounded in m. To see this, count ordered triples of kernel vectors by their span dimension d≤3: there are at most [m choose d]_q q^(3d) such triples, each killed with probability q^(-md); the sum is bounded using [m choose d]_q≤c_d^(-1)q^(d(m−d)). The normalizing moment for the first-step tilt is ≥1. The same contraction gives the same uniform exponential order thereafter. This yields uniform relative errors for the census and tilted census in addition to path TV.

## Archive splices
- [September size-six Gilbreath extinction analysis](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/gilbreath_size6_extinction_20260926.md) distinguishes the surviving Markov reduction from the superseded tail conjecture.
- [Rule 30 terminal phase under weak tilt](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/hadamard_rule30_terminal_phase_weak_tilt_20261211.md) keeps terminal reweighting distinct from convergence of the physical record.
- [October return-kernel core transplants](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/return_kernel_core_transplants_20261030/AUDIT.md) compares actual controller paths rather than just eventual return depth.
