# Distinct interval faults at the short dyadic dropout boundary

[Lagrange's all-depth interval law](https://github.com/eliottcassidy2000/math/blob/34ca514bdfe8bc20c9eefa98b958aefa31128583/research/gilbreath_pure_run_contiguous_xor_dropout_exact_all_depths.md) gives clean fixed/adaptive cost and counts one fault when every single vertex flip is unsafe. This note closes the missing short-dyadic range for all fixed fault loads.

Let N be the number of prefix sites of a supplied binary pure run. Put P=t+1, a power of two, and assume P<N<2P. The accepting condition is D^P z=0 in the prefix tape z, i.e. z_i=z_(i+P) for each of M=N−P disjoint pairs. Write K=2M for the number of endpoints in those pairs, and call the remaining sites free. A fixed bank of distinct intervals is a simple graph, one edge per interval; demanding distance D=2e+s+1 protects against e wrong replies and s erasures. By linearity, the exact separation condition is that every cut separating one of the M pairs has size at least D.

The minimum number of edges is
```
 KD/2                         if 1≤D≤K−1,
 binom(K,2) + K(D−K+1)        if K≤D≤N−1,
 impossible                  if D>N−1.
```
When N=P, there are no required checks and the cost is zero for all loads.

**Lower bound.** Every paired endpoint has degree at least D since its singleton cut separates a pair. Sum degrees over the K endpoints. Each edge counts at most twice, and at most binom(K,2) edges can count twice. This yields both lower bounds; the degree cap gives impossibility above N−1. Prefix site zero causes no exception since every cut can be represented by the shore omitting zero.

**Attainment.** At distance one use the M pair edges. For 2≤D≤K−1 use the [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) of connectivity D on the K even-numbered endpoints, with KD/2 edges; ignore free sites. For D≥K, take the clique on the K endpoints and join each of its vertices to the same R=D−K+1 free sites. Do not put edges among the free sites. A cut separating t endpoints from K−t has at least t(K−t)+R min(t,K−t) crossings, at least (K−1)+R=D. Free sites here act as shared relays despite not being part of the target. In the smallest nontrivial window, N=P+1, one pair is tested: distance D costs exactly 2D−1 reads, a direct edge plus D−1 length-two paths.

The theorem does not certify the cap or the pure-run promise. The million-prime mixed separator and arbitrary-XOR counts concern a different observation model.
