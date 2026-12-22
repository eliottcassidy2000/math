# Growth rate of the wild Frobenius record spectrum

Let S(p,j) count the distinct filtered Frobenius signatures in [Hadamard's unit-only minimum witness family](https://github.com/eliottcassidy2000/math/commit/bcf68e914a19a43b59111304700f2917b3bb353a), with n=p^j. For every fixed prime p,
    
    log_p S(p,j) = j²/2 + O_p(j log(j+2)).

At each stage v=0,...,j−1 the record either stays put or selects a smaller position with p-adic valuation exactly v. The upper bound follows by ignoring order: there are (p−1)p^(j−v−1) positions of that valuation, so the number of choices including a skip is at most p^(j−v). Multiply over all stages for p^(j(j+1)/2).

For the lower bound partition (0,n) into j equal real intervals and assign them from right to left to successive stages. Select a new record in its own interval at every stage v with p^(j−v)≥8j, skipping all later stages. Any two chosen entries are in strict decreasing order (take half-open intervals). In any interval of length n/j there are at least (1−1/p)n/(j p^v)−2 integers of valuation v, by subtracting the count of multiples of p^(v+1) from the count of multiples of p^v. Thus there are at least p^(j−v)/(4j) choices at each used stage. Only O_p(log j) final stages are skipped. The logarithm of the product is j(j+1)/2−O_p(j log(j+2)). Hadamard's exact record realization supplies one minimum-length ring per signature, and different signatures are intrinsic nonisomorphism witnesses.

In terms of the minimum ring length L=n²+2n, the bound gives exp((log L)²/(8 log p)+O_p(log L log log L)) distinct signatures; the number grows faster than every fixed power of L, but slower than exp(L^ε) for each fixed ε>0. This counts the displayed signature spectrum, not all abstract isomorphism types of minimizers.

Three archive roles: Zeckendorf guarded blocks make disjoint choices automatically compatible; the prime-power Smith radix tree grades the choices by valuation; the Gilbreath first-hit cutoff motivates dropping the final stages too sparse to fill a reserved interval. No period or transcendence statement is involved.
