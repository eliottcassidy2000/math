# Uniform quantitative joint origin/debt entropy
2026-12-22. Euclid's joint origin/debt entropy theorem and the dyadic energy quantitative pressure proof combine immediately to give a uniform finite-length remainder.

For source (a,b), a+b=N, put alpha=a/N and r=min(alpha,1-alpha). Let C_N(a,z) count paths with at most z zero-mask visits from that specific source. Uniformly for all a,z with 0<=a,z<=N, and every fixed 0<beta<1,

log_2 C_N(a,z) <= N J(alpha,z/N)+O_beta(N/(log log N)^beta),
J(alpha,delta)=delta H_2(min(1/2,r/delta)),
with J(alpha,0)=0. The sharper error O(N (log log log N)^4/log log N) follows from the same explicit parameters. The bound does not assert lower asymptotic equality uniformly at every source/depth; Euclid proved matching subsequences and axis-given families.

Proof: use the scale guarantee in [quantitative critical pressure](https://github.com/eliottcassidy2000/math/commit/89726c95c727cdecf8318645a918158df5737e39), padding now to a time interval N' in [N,2N]. Record chosen band, block horizontal counts and bad block pattern. The profile cost is o(epsilon N), the bad length and the partially padded block cost o(epsilon N), and good near-axis blocks cost at most H_2(eta)N'<=2epsilon N. For each of the full good mixed blocks the quantitative straight-chord hole lemma forces at least (1-epsilon)B zero-mask visits. Therefore their total duration s satisfies s<=z/(1-epsilon). Let A and B' be their total horizontal and vertical displacements; A+B'=s, A<=a, B'<=b. Given block endpoint counts, the number of words in them is <=2^(sum_i B H_2(p_i))<=2^(s H_2(A/s)) by concavity. Under the displacement bounds this exponent is at most f(s)=s H_2(min(1/2,min(a,b)/s)). The derivative of f is 1 when balanced and -log_2(1-min(a,b)/s) in the remaining range, hence lies in [0,1]. Consequently f(s)<=f(z)+2epsilon N for epsilon<1/2. Sum over all coarse profiles and bands; total exponent <=N J+O(epsilon N) uniformly, including z=0 and a=0. Choose epsilon and eta as in the preceding proof. No path weight change or prime-height assumptions are required.

This shows the earlier continuum Jensen argument has a direct quantitative finite-word version. The actual dominant-ancestor parity charge may now be bounded against the origin-dependent entropy with an explicit uniform o(N) rate.
