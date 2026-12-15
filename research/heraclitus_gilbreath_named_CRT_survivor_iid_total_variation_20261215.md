# From the CRT tail count to the entire named survivor set

Extends [Kaczynski's fixed-head moments](https://github.com/eliottcassidy2000/math/blob/78e619eccff06e1fac818e60f76d02cf1cb3ea15/research/gilbreath_class_averaged_reflection_menu_tail_poisson_law.md) and [Euler's Poisson–binomial count law](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797302541148419). Fix the head menu of n distinct gaps in [1,B], n≥2. For primes ℓ>2B, the 2n residues associated to the names are distinct in the unit group. Each prime independently deletes no name or singles out precisely one label, with fixed probability qℓ=2/(ℓ−1) per label; choosing a previously dead label changes nothing. This is the uniform CRT model.

Let X be the whole named survivor vector, I independent Bernoulli labels with matching marginal s=∏(1−qℓ), and t=∏(1−2qℓ) be the survival probability of two specified labels. Then
     
    TV(X,I) = TV(|X|, Bin(n,s))
    2(s²−t) ≤ TV(X,I) ≤ min{1, n(n−1)(s²−t)}.

Thus *any* rule on named gaps, even one that treats the smallest surviving gap differently, has a controlled expectation error for a [0,1]-valued output. Both constants coincide at n=2, so TV is exactly 2(s²−t) there. This independent approximation has the same label space; the independent, nonidentical Bernoulli variables used to represent the count are not physical labels.

Proof. X and I are exchangeable, hence each conditional law given the count r is the same uniform law on r-subsets. Partition by count to obtain the equality. For the lower bound, any two labels have probabilities (t,s−t,s−t,1−2s+t); subtracting the iid law gives entries of absolute size s²−t in all four cells (each factor 1−2qℓ≤(1−qℓ)²). Projection cannot increase TV.

For the upper bound, Euler's root argument realizes |X| as a Poisson–binomial with parameters a_i in [0,1], padding zeros if necessary. One may see the root argument directly: the update P↦P+q(1−z)P′ alternates in sign at distinct nonpositive roots of P. It has a root between each adjacent pair, plus one to their left if its leading term survives (q·deg P <1); if the leading term drops no additional root is needed. The repeated-root case follows by perturbation; positivity and normalization also follow directly by applying the update to z^r. Factoring gives the stated Bernoulli representation.

Replace any pair a,b by their average twice. Their two-variable *sum* law changes in TV by (a−b)²/2, exactly the drop in energy Σ(a_i−s)². The same bound applies after adding the other independent variables. Repeatedly average a current largest and smallest parameter: the energy decreases geometrically since (max−min)²≥energy/n. Telescope, then pass to the equal vector. The initial energy is n s(1−s)−Var(|X|)=n(n−1)(s²−t) by the first two exact moments.

Replay fixture: n=B=4, tail primes {11,13,17,19}, s=14/27, t=7/30. Direct enumeration on the 16 bitmasks gives TV≈0.1371392121, in [0.0710562414,0.4263374486]. If Λ=Σ(qℓ/(1−qℓ))² then s²−t≤s²Λ, so with λ=ns the full-label error is at most λ²Λ. For bounded λ and B→∞ this is O(1/B), even before one surrenders the names and makes a Poisson approximation. The argument is conditional on the head menu and uses independent uniform CRT residues at each added prime. It does not establish this independence for branches constrained to actual primes, nor a Gilbreath wall bound.
