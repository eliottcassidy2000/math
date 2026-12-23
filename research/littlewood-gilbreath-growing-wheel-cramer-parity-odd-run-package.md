# Growing primorial wheel: simultaneous Cramér-scale gaps, sharp parity and uniform odd-divisibility control

2026-12-23. Extends [the fixed-wheel adjacent-gap unit-walk theorem](https://github.com/eliottcassidy2000/math/commit/f072287ec144bbd5cb410f60acfc2925eed81928), the [all-depth parity run limit](https://github.com/eliottcassidy2000/math/commit/7e788a62a01f889993849c7792f36f9b7d53b763), and the peer [growing-wheel prefix-height parity criterion](https://github.com/eliottcassidy2000/math/commit/b1332cf274965c4570770465c066a76868cee11e). The user's requested statistical package now holds even for wheels much larger than the expected distance in number of retained candidate phases. This remains a null model, not a theorem about actual primes.

## Setup and result

For X large, choose
    y = a log log X * log log log X,  fixed 0<a<1/log 3,
    W = product_(prime ell<=y) ell,
    r=omega(W), delta_1=phi(W)/W.
Independently retain each positive integer coprime to W with probability
    p=1/(delta_1 log X)
(fixed throughout a given trial, with p<1 eventually). Start from any retained candidate phase and take the next N=floor(X/log X) half-gaps; including or omitting the first initial bit changes nothing in the leading bounds.

With probability tending to one:

1. The largest full gap is <=(1+eta) log²X for every fixed eta>0.
2. The longest constant parity run across the whole absolute half-gap difference triangle has length (2+o_P(1)) log_2 N.
3. Simultaneously for EVERY integer modulus q>=2 (hence every odd prime), the longest q-divisible run across that triangle is at most
    (2+eta) log N / rho_W (1+o(1)),
where
    rho_W=product_(3<=ell<=y, ell prime) (ell-2)/(ell-1)
         ~ 2 e^(-gamma) C_2 / log y.
Here C_2=product_(ell>2)(1-1/(ell-1)^2) is the usual convergent twin-prime-product constant. Thus the uniform upper scale is O(log X log log log X).

Unlike the earlier growing-wheel estimate based on p*phi(W)->0, the present choice has p*phi(W)->infinity. The uniform conditional estimates come instead from elementary inclusion-exclusion discrepancy.

## 1. Candidate count and twin-start discrepancy

For ANY interval I of L consecutive integers, inclusion-exclusion gives
    C(I)=# {n in I : gcd(n,W)=1} = delta_1 L + O(2^r)
uniformly in translation. For the twin-start predicate T(I)=# {n in I : gcd(n(n+2),W)=1}, there is one forbidden residue at ell=2 and two distinct forbidden residues at every odd ell|W. Expanding the product of these local exclusion indicators gives at most 2*3^(r-1) congruence terms. Each counts its arithmetic progression within O(1), so
    T(I)=delta_2 L+O(3^r),
    delta_2=(1/2) product_(ell|W,ell>2)(1-2/ell).
Thus delta_2/delta_1=rho_W. In a block of K consecutive W-candidates choose the intervening raw interval whose candidate count is exactly K. Subtract rho_W C from T to obtain
    # twin-starts in block = rho_W K + O(3^r),
uniformly in K, starting phase and W. The twin predicate includes the right neighbor outside the block if applicable. Since 3|W, these twin-start pairs are disjoint: no three consecutive odd numbers are all candidates.

## 2. Geometric thinning turns prefix discrepancy into overlap

Let t_k in {0,1} be the twin-start indicator of the kth candidate after the previous retained one, and x=1-p. The kth retained-successor probability is p x^(k-1). Adjacent possible half-gap values correspond to the twin pairs; each pair's lesser probability is p x^k. Hence the conditional adjacent-pair mass is exactly
    c_i=p sum_(k>=1) x^k t_k.
The prefix discrepancy above and summation by parts yield
    c_i = x rho_W+O(p 3^r)
uniformly in the starting phase: if S_k=sum_(j<=k)(t_j-rho_W), then sum x^k(t_k-rho_W)=(1-x) sum x^k S_k=O(3^r). This replaces a whole-period p*phi(W) restriction by the actual prefix discrepancy bound. The first pair containing the previously retained point is excluded, as required for possible successors.

By Mertens' product and PNT,
    delta_1~e^(-gamma)/log y,
    rho_W~2 e^(-gamma) C_2/log y,
    r=(a+o(1)) log log X.
Therefore p3^r/rho_W =O((log y)^2 3^r/log X)=o(1) because a log3<1. Thus c_i>=rho_W(1-o(1)) uniformly over ALL prior phases and histories. The same bound holds after conditioning on less information by taking a mixture.

The rightmost-raw-entry unit-walk lemma from the prior note implies that an absolute-difference output can be divisible by q only on a raw-input set containing no adjacent integers, for any depth and q>=2. Hence a specified L-cell divisible run has conditional probability <=(1-rho_W(1-o(1)))^L. No comparison gate assumptions are needed.

## 3. Uniform parity bound on the same growing wheel

Let chi_4 denote the real character on odd integers, +1 at 1 mod4 and -1 at 3 mod4. Over a raw interval I, expand coprimality to the ODD part of W by inclusion-exclusion. Each term for an odd divisor d has
    sum_(n in I,d|n) chi_4(n)
      = chi_4(d) sum_(m in I/d) chi_4(m) = O(1)
because the character is periodic of mean zero (even integers contribute zero). Thus the signed sum of candidate parity signs in any candidate block is O(2^r), uniformly in its length and phase. Under geometric thinning the conditional mean of the next sign is p times a discounted prefix sum, so absolute conditional bit bias is O(p 2^r)=o(1). The prior all-depth rank/intersection theorem then gives the sharp constant-run parity limit 2 log_2 N, without assuming iid signs or independent Pascal cells.

## 4. Cramér-scale maximum gap and simultaneous all moduli

Conditional on any prior retained location, a full interval of length L has at least delta_1 L - O(2^r) candidate sites. Independent retention gives next-gap tail at most
    exp[-p delta_1 L+O(p2^r)].
Put L=(1+eta)log²X. Since p delta_1=1/logX exactly and p2^r=o(1), the probability a given gap exceeds L is <=X^(-(1+eta)+o(1)). Union bound over N gives assertion 1, uniformly in initial phase. No bound on the worst spacing of the unthinned wheel (Jacobsthal) is needed.

Every half-gap and subsequent absolute-difference cell is at most H=ceil(L/2) on this event. Divisibility by q>H is then identical to the zero event, so there are only H+1 distinct modulus conditions to test. The number of row/window starts is at most N². Thus for run length R
    P(any q>=2 divisible run of length R AND gap cap)
      <= (H+1)N² [1-rho_W(1-o(1))]^R.
Since log H=O(log log X)=o(log N), choose R=(2+eta)log N/rho_W, which makes this bound tend to zero. This proves the simultaneous claim. The gap-cap failure probability tends to zero independently as shown above.

## Actual-prime evidence this isolates

The crucial extra input for a stochastic transfer to actual primes is a UNIFORM conditional probability of possible next gaps at neighboring half-gap values, not merely a one-bit residue frequency. The wheel can have excellent unconditional CRT frequencies but still lacks a known prime-adjacency lower bound. Here independence of the *retention decisions* provides both geometric weighting and a continuous supply of paired alternative outputs. The model therefore verifies all the specified scale requirements jointly, but it cannot by itself verify them for real consecutive primes or prove Gilbreath's leading wall.

There is a quantitative price for enlarging the sieve wheel: the uniform odd-modulus run cap grows from O(log X) on a fixed wheel to O(log X log y) because adjacent candidate pairs thin by rho_W. The parity threshold stays exactly 2 log_2 N because its relevant discrepancy is the signed prefix sum rather than physical magnitude pairs.

## Archive

* [Prime-ending circulation and ghost parity](https://github.com/eliottcassidy2000/math/commit/b1332cf274965c4570770465c066a76868cee11e): uses prefix heights for conditional bias, and shows static cut winners change with wheels; here elementary inclusion-exclusion proves a uniform bound even on wheels of increasing size.
* [Gilbreath ternary even-cone Rule90 lift](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/research/gauss-gilbreath-ternary-rule90-even-cone-law.md): odd-prime gates do not retain the binary linear structure; the right-edge unit-walk lemma avoids any need to decode them.
* [Hadamard far-prime wheel gap plateau](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/hadamard_wheel_far_prime_gap_plateau_20261214.md): exact individual wheel gaps can be enormous; this proof controls *thinned* gaps through volume discrepancy instead of worst candidate gaps.
* [Coprime-lens CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76) explains why named prime-pair membership and multiplicity of geometric shifts must remain distinct.
* [Adjacent half-gap overlap theorem](https://github.com/eliottcassidy2000/math/commit/f072287ec144bbd5cb410f60acfc2925eed81928) supplies the actual sign-independent divisibility argument.

All claims in this note concern the explicit independent-thinning model and deterministic sufficient conditions. No actual-prime Cramér-scale bound, Gilbreath proof or odd-prime divisibility theorem for actual primes is asserted.
