# Critical tournament spine mass partition: exact size-biased stick breaking

Circular pass 072 (000030 manifest only; independent combinatorial probability, source methods excluded). At the tribonacci critical arity weight a*=tau² from 068, let D(z)=S(z)+C_(a*)(z)=1-A sqrt(1-z/rho)+O(1-z/rho), A>0. A weighted self-converse class of half-size m consists of a sequence of nonterminal spine tokens of positive sizes summing to m (odd parity), or with one final SCC pair (even parity). Sample tokens without replacement with probability proportional to their current size, including any even terminal. Write J_i for selected sizes and F_i=J_i/(m-sum_{h<i}J_h) for the fraction of remaining mass selected.

**Theorem.** For every fixed k, (F_1,...,F_k) converges jointly to independent variables V_i~Beta(1/2,(i+1)/2), i=1,...,k. Consequently the normalized ranked token masses converge in l¹ law to the decreasing rearrangement of [V_i prod_{h<i}(1-V_h)] (the Poisson–Dirichlet parameters 1/2,1/2). In particular the fraction seen by a single random paired vertex is Beta(1/2,1), with expected fraction 1/3; the limiting expected sum of rth powers of all normalized masses is 1/(2r-1) for every real r>=1. This is NOT a single giant token: macroscopic random shares persist.

Moreover the S/C types of the first k picked tokens become independent Bernoulli marks, independent of their fractions, with carousel probability 1/(1+tau²)≈.771844506346. This differs from the ordinary (unconditioned critical Boltzmann) token-count probability 1/(1+tau)≈.647798871261.

Proof. Put d_j=[z^j]D, B=1/(1-D), and terminal factor U(z)=1 or S(z). Write b_m=[z^m]U B. For specified sizes j_1,...,j_k selected in order from distinct nonterminal tokens, t=sum_i j_i<=m, the exact probability is
```
(k! / b_m) [z^(m-t)] U B^(k+1) * prod_i [d_(j_i) j_i/(m-sum_{h<i} j_h)].
```
Cut out the selected tokens, leaving k+1 ordered sequences; k! accounts for their actual ordering in the original spine, regardless of repeated sizes (positions remain distinct). Their selection probabilities are the named size-biased denominators. For even parity, any outcomes selecting the terminal are omitted here, but included in the original probability measure.

Critical coefficient transfer yields
d_j ~ A rho^-j/(2sqrt(pi) j^(3/2)),
b_m ~ U(rho)rho^-m/(A sqrt(pi m)),
[z^n]U B^(k+1) ~ U(rho)rho^-n n^((k-1)/2)/(A^(k+1)Gamma((k+1)/2)).
For x_i=j_i/m in a compact subset of the strictly positive simplex t/m<1, the probability times m^k converges uniformly to
```
c_k (1-sum_i x_i)^((k-1)/2) prod_i x_i^-1/2 / (1-sum_{h<i}x_h),
c_k=k! sqrt(pi)/(2^k pi^(k/2) Gamma((k+1)/2)).
```
Use w_i=x_i/(1-sum_{h<i}x_h). Its triangular Jacobian is prod_i(1-sum_{h<i}x_h). Substitute x_i=w_i prod_{h<i}(1-w_h); the density becomes c_k prod_i w_i^-1/2 (1-w_i)^((i-1)/2). The product beta normalizations telescope to c_k, by the gamma duplication identity. Hence density integrates to one. Compact Riemann sums establish convergence on compact subsets; since limiting mass is one this also proves no mass is lost at the boundary or to the terminal. This verifies both parities without any claim of a terminal exponential moment at critical.

For explicit S/C marks replace the corresponding d_j by individual generating-function coefficients. Their square-root constants have proportions S'_H(tau)/(S'_H+C'_H)(tau) and C'_H(tau)/(S'_H+C'_H)(tau); using 1-a*tau=tau(1+tau) gives the carousel proportion 1/(1+tau²). Each selected token contributes separately, so all limiting marks factor from the sizes.

Finally the expected residual fraction after k limiting selections is prod_{i=1}^k (i+1)/(i+2)=2/(k+2). Finite-dimensional convergence gives the same limiting residual expectation for the finite classes (bounded residual). Truncation and Markov thus upgrade to l¹ convergence in distribution in size-biased order, and sorting nonnegative sequences is l¹-nonexpansive, yielding the ranked limit. For r>=1 the expected sum of rth powers equals E[(J_1/m)^(r-1)] by size-biased sampling, tending to E[V_1^(r-1)]=1/(2r-1).

Three roots: [beta integral skew precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-integral-calibrates-skew-precision-digit-pair.md) preserves named scale; [exact beta-moment threshold fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md) retains the beta kernel instead of only mean; [irregular packed BSD displacement mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-irregular-packed-cut-equal-displacement-mass.md) distinguishes actual occupied mass from count. Gauss and Fermat's Smith giant-row condensation is the direct comparison: their conditioned mass has one giant row; the critical carousel sequence instead has a full random mass partition. No unrestricted tournament, actual prime, or global shtuka claim.
