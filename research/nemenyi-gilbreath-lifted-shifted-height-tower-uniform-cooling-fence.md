# Lifted shifted-height Gilbreath towers: macroscopic cooling between arbitrary rows
2026-12-22. Extends the full-coordinate tower compiler of Euclid and the uncapped independent geometric model analysis. The new ingredient is a height GAP bound in an arbitrary *derived* row, not merely the initial raw cap. Applies after conditioning on a sparse set of named raw spikes, without assuming derived heights independent.

## Exact conditional tower bound
Take any triangle based at derived row r>=0, base length m+1 (m subsequent difference steps), bottom value exactly A>=2, base maximum <=A+w (w>=0 integer). Its raw support is length m+1+r. For independent raw nonnegative integer variables with 2-separated concentration bounds rho_i, condition on any named subset S of raw coordinates having specified values (with positive probability). On the other coordinates retain the original independent laws. Then the event has conditional probability at most
  binom(m+2w,2w) * max over paid subsets J, |J|=m+1, product_{i in J minus S}rho_i.
The paid subsets are in the raw support. If all rho_i<=rho, this is at most binom(m+2w,2w) rho^max(0,m+1-|S|).

Proof: the proof of [Chase–Hunter–Tao Lemma 3.13](https://arxiv.org/html/2607.08712v1#S3.SS3) starts the attained tower at EXACTLY the bottom height, so d_1=A and the other tower heights are a strictly increasing subset of {A+1,...,A+w}. (The statement of the lemma alone does not emphasize the fixed first value.) Euclid's exact geometry count on a base length ell=m+1 is [x^ell] x/(1-x) T(x)^(k-1), T=x(2-x)/(1-x)^2. Sum over the binom(w,k-1) possible remaining levels: since 1+T=(1-x)^-2, the result is
[x^(m+1)] x/(1-x)*(1+T)^w = binom(m+2w,2w).
In particular w=0 gives exactly one descriptive tower.

For each tower lift the full-coordinate compiler from the derived row to the raw row. A derived interval [l,h] corresponds to raw interval [l,h+r]. Start with the topmost tower's derived interval [l0,h0], first reveal its left r raw coordinates [l0,l0+r-1] freely (none if r=0). Test its derived cells in increasing order: the cell at x reads the raw interval [x,x+r] with one new right endpoint. The required value is in {0,d_k}, a 2-separated set since d_k>=2. With all other raw variables in the cone already exposed, the allowed new endpoint values are 2-separated by the original endpoint fold lemma. At successive lower tower rows, Euclid's compiler expands the derived known interval by one left or right endpoint at a time; its raw lift expands by exactly the same new endpoint. Each tested cone gains only one previously unread raw site and has the opposite endpoint within the known interval. Exactly m+1 raw sites are paid, all different. Sites in S are known and may be freely bypassed in payment; independence of the unconditioned sites still gives the product. The free r block and already exposed marked values cannot change the fresh-coordinate probability bound. This is not a conditional independence assumption for a transformed row.

The proof without arbitrary S also works for any dependent raw tape with the two-sided contiguous-interval conditional 2-separated probability bounds, because the compiler's ordinary reveal order remains contiguous. Do not assume the same under arbitrary extra conditioning in a dependent tape.

## Uniform cooling in the independent uncapped Cramér model
For a tape with n raw geometric entries with ratios v_i=log i/(2+log i), rho_i=1/(1+v_i). Fix any lambda strictly below delta_*=0.14690768667..., the solution to
 (1+2delta)log(1+2delta)-2delta log(2delta)=log 2.
Let h_n≫n/log n (and <=n), e.g. n/sqrt(log n). With exceptional probability exp(-omega(n/log n)), the following holds simultaneously for EVERY subtriangle of the raw array whose vertical depth m>=h_n:
 if its bottom height A>=2, then max height on its base row minus A >lambda m.

Indeed separately exclude raw overflow max X_i>n^2, with probability <=n v_n^(floor(n^2)+1)=exp(-omega(n/log n)). All derived heights otherwise <=n^2. Union bound over the polynomially many placements, start/end depths and integer bottom heights A<=n^2, with w=floor(lambda m). For each, product of m+1 paid rho_i <=exp(-m log 2+o(m)) uniformly: indices <=sqrt n contribute O(sqrt n), others O(m/log n) excess over -log 2. Both errors are o(m) for m>=h_n. Stirling on the binomial gives exponent <= -c_lambda m with c_lambda>0. Polynomial union leaves exp(-omega(n/log n)). The same statement is uniform after conditioning on ANY sparse set of |S|=o(h_n) known raw spikes of values <=n^2: skip them in the product, losing o(m), and the other entries retain their independent laws. Conditioning can be to arbitrary fixed feasible values, with no distributional approximation of the derived rows.

In particular on the final apex failure event F_n, and apart from this negligible exceptional probability, the row maximum M_r must obey
 M_r > A_final + lambda(n-1-r)
whenever n-1-r>=h_n, and more generally M_r-M_s>lambda(s-r) whenever M_s>=2 and s-r>=h_n. The latter uses the base interval below the maximizing cell at row s. The endpoint-spike lower probability exp(-(1+o)n/log n) means the exceptional event is also negligible CONDITIONALLY on failure. Thus failure-scale trajectories must cool at a uniform positive linear rate between ANY two well-separated rows while nonbinary. Dropping the entire row to a sublinear cap at a macroscopic time before the apex kills almost all failure-scale probability, however many large spikes were present initially.

## Actual dominant-path alternative-height certificate
For the selected dominant path ending at a positive apex, write H_r for its selected height at row r (depth increases from raw to apex). For r<s with s-r>=h_n and H_s>=2, let Q_{r,s} be the maximum on the row-r base of the backwards cone of the selected row-s cell. The same theorem gives
 Q_{r,s}-H_r > lambda(s-r) - sum_{j=r+1}^s b_j,
where b_j are the actual sibling heights, by the telescoping subtraction receipt H_r-H_s=sum b_j. If sibling debit is less than lambda(s-r), a different earlier cell in that SAME cone must be higher than the selected path, by the displayed gap. This is a real alternate height witness, not a second raw spike claim (both paths could have the same raw ancestor). Conversely segments on which the selected earlier cell already maximizes the base cone must pay >=lambda times their length, regardless of their Rule90 mask debt. The specific remaining target is to price these alternate-height witnesses and prune cases where they all descend from the same raw spike.

## Historical routes
- [Periodic Gilbreath wall sharp large-cap cooling slope](https://github.com/eliottcassidy2000/math/commit/bc66e0ab54b15074edf5f8f38ac9d24ab98731fd) gives a real cooling-rate question rather than a parity count; here the probability proof uses lifted towers instead of a periodic wall assumption.
- [Submask budget cooling a finite Gilbreath strip](https://github.com/eliottcassidy2000/math/commit/e5e732db07d57a93bf7cbc533ef6d8a76995f12a) retains actual charged sibling ticks; the alternate-height certificate now detects where the selected path failed to pay a linear debit.
- [October shifted Pascal/Syracuse tower](https://github.com/eliottcassidy2000/math/commit/37bf82ebfd01b523826de064c4ad3edd3af6c8bb) suggests retaining the deeper raw readout of every derived level, rather than assigning independent random phases at the new row.

No proof of unrestricted rate one or actual prime adjacency. This is a new shifted-row magnitude fence using the same rigorous conditional concentration input.
