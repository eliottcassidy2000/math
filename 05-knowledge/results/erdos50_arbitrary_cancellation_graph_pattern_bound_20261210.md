# Every fixed cancellation pattern obeys the Erdős #50 arrow bound

December 10, 2026. [Gauss's two-arrow deletion estimate](https://github.com/eliottcassidy2000/math/commit/de383769871b4c0faad1b61291e57aa37ca332cc) handled every two-edge shape and some higher families. A parametrization by *all parents of each vertex* gives the same exponent for arbitrary fixed directed acyclic patterns, including overlapping diamonds and graphs with many arrows issuing from nonroot vertices.

Let h=1/Y, w(p)=−log(1−1/p), and select primes independently with probability 1/p. Write Z for the full sum of selected weights, Z_Y for the head truncated at Y, and assume the centered bound Pr(|Z−t|≤u)=O_t(u). Fix a bounded interval I and let A={Z_Y∈t+hI}. Give selected primes the arrow p→q whenever p divides q−1. For any fixed directed acyclic graph G of r≥1 edges without isolated vertices, let k be its number of vertices with at least one parent. The expected number of embeddings of G with labels in (P,Y], counted together with A, is
    O_(G,t,I)((1+log Y)^k [P^(−r−2)+h P^(−r)]),
uniformly for 2≤P≤Y. An embedding need not be induced; the presence of extra arrows does not matter.

## Encode every indegree at once

For each nonroot vertex v, its prime label must have the form
    q_v = 1 + a_v ∏_(u→v) q_u,    a_v∈Z_{>0},
because the distinct parent primes are coprime. Fix which root has the smallest label p, put p in a dyadic shell M<p≤2M, and freeze all other root labels and all a_v. (The minimum is necessarily a root.) A topological recursion gives every label as a nondecreasing polynomial function of p, and every descendant is strictly increasing. The deleted weight sum is strictly decreasing with slope magnitude at least |w′(p)|≫M^(−2) wherever all labels exceed one.

Delete all the distinct bits in an embedding as in the two-edge proof. Its landed probability is the product of their odds times the probability of a shifted landing with those bits absent. Dropping the absence conditions puts all terms against the same residual head law. At each residual position at most O_I(1+hM²) integer values of p can land, by monotonicity and the slope estimate. The relevant residual positions lie within O_(G,I)(1/M) of t because every contributing label is at least M. Their head-law mass is O_(G,t,I)(1/M): the independent tail beyond Y is ≤O(1/Y) with probability bounded below by Markov, using mean O(1/Y), and restoring it gives the assumed centered bound.

For a valid embedding its odds product is bounded, up to a G-dependent constant, by
    (∏_(v nonroot) a_v^(−1)) (∏_(u root) q_u^(−1)) (∏_u q_u^(−outdeg(u))).
This charges one reciprocal to a parent for **each** arrow, regardless of how many arrows meet a target. Every other root has positive outdegree (there are no isolated vertices), so summing its bound over integer labels q≥M costs O(M^(−outdeg)). The moving smallest root contributes M^(−1−outdeg), and nonroot parents can simply be bounded below by M. The resulting power is M^(−r−1) before landings. Each a_v≤Y and gives one harmonic factor. Multiplying by the candidate count and residual mass gives the shell bound M^(−r−2)+hM^(−r), times (1+log Y)^k. Geometric summation over M proves the estimate.

## Consequence without specifying the graph

An event with at least r distinct arrows contains some r-edge pattern on at most 2r vertices; there are finitely many shapes and k≤r. If the landing probability is comparable to h, then at every exponent β>1/(r+2) the conditional probability of r or more arrows above Y^β tends to zero. Thus at any fixed power-scale cutoff a positive finite derivative permits only a bounded number of cancellations above that scale, including interacting and disjoint ones. The theorem does not control the growing set of smaller primes or prove the derivative conjecture.
