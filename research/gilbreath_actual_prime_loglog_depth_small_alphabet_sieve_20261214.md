# A growing-depth sieve for exact small-alphabet Gilbreath rows

[Weil's joint period sieve](https://github.com/eliottcassidy2000/math/blob/cd06dcc56fc123fee5df53c9ae64a8acae443ee5/research/weil_gilbreath_actual_fixed_depth_exact_height_periodic_run_sieve_20261214.md) and [Riemann's dimension bound](https://github.com/eliottcassidy2000/math/blob/cba295573c2aff4eceff6819483dafa3c42966e4/research/gilbreath_actual_prime_fixed_depth_low_dimension_output_sieve.md) allow unknown output heights at fixed depth. The following lets both the row depth and alphabet size grow, with the order of symbols completely unconstrained. It concerns exact integer heights, not a color modulo an odd prime.

**Theorem.** Fix ε>0, A≥1, put L=log X, and suppose X^ε≤H≤X and X≤x≤2X. Uniformly for integers 1≤d,P≤(log log X)/10, take k=ceil(2(A+2)(d+P+1)). The number of starts of k consecutive row-d entries on actual odd primes, with complete input window contained in (x,x+H] and using at most P different exact heights, is O_(ε,A)(H/L^A). Thus a whole run using at most P heights and contained in that prime window has length O_(ε,A)(H/L^A)+k−1, even if the values and their order are both unknown. All logs are natural. No maximum-gap bound is assumed.

## Backward branching instead of freezing the whole sign cone

There are d+k gaps and s=d+k+1 prime sites for one block. Discard blocks containing a gap beyond B=ceil(L^(A+2)); by summing the actual gaps inside the physical interval, at most O(sH/B) starts are lost.

Use the common translation g_i=u+v_i with v_0=0; all outputs at positive depth are independent of u. For one next output, fix the previous d gaps and vary only the newest. Its effect travels only on the right boundary of that cone, so the requested height is reached by d successive maps t→|t−b_j| with fixed drivers. Each step has at most two inverse images, including ties, so prescribing that output allows at most 2^d newest gaps. This can be iterated k times without selecting the internal sign pattern. The first d−1 independent shape coordinates have at most (2B+1)^(d−1) choices. A k-word using at most P heights in [0,B] can be encoded by a catalog of P heights, padded if needed, and k choices of catalog index. Therefore the bounded-gap shapes number at most
```
(2B+1)^(d−1) · 2^(dk) · (B+1)^P · P^k.
```
The saving over enumerating every triangular sign pattern is essential for keeping the sieve uniform.

## Uniform sieve for one marked prime layout

For a fixed layout of s distinct offsets (depending on u), let ν(p) count their occupied classes modulo p, and use only primes p>s³. Then g(p)=ν(p)/p≤1/2. The known prime sites exceed X, so they survive all small-prime sieves considered here without a small-prime exception. With z=H^(1/20), the elementary Selberg upper bound is H/G(z)+O(z^6), where G(z)=sum_{j≤z} μ²(j) product_{p|j}g(p)/(1−g(p)), restricted to the used primes.

For clarity, this uniform error follows directly from the weights. For squarefree d supported on used primes write g(d)=product g(p), w(d)=product g(p)/(1−g(p)). Set y_j=μ(j)w(j)/G(z) on j≤z, zero otherwise, and solve y_j=sum_{d:j|d}λ_d g(d) by inversion. Then λ_1=1 and |λ_d|≤w(d)/g(d)≤2^ω(d)≤d. Expanding the standard square majorant for the sifted count gives main quadratic form sum_j y_j²/w(j)=1/G(z); the identity is g([d,e])=g(d)g(e) sum_{j|(d,e)}1/w(j). The congruence count discrepancy has modulus [d,e] and at most ν([d,e])≤[d,e] classes, so the total error from all d,e≤z is at most sum de[d,e]≤z^6.

Let Δ be the product of the positive differences of all distinct offsets. Take y=z^(1/(C s)) for a sufficiently large absolute C. For primes s³<p≤y not dividing Δ, ν(p)=s and w(p)≥s/p. Under product weights s/p on squarefree divisors, the mean of log d is at most s·sum_{p≤y}(log p)/p≤(log z)/2 with this choice of C. Thus at least half the Euler-product mass lies at d≤z. Mertens' product bound (the correction sum s²·sum_{p>s³}p^(−2) is O(1)) yields
```
1/G(z) ≤ (C_ε s log(2s)/L)^s · product_{p|Δ,p>s³}(1+s/p).
```
The constants are absolute except for the relation log H≥ε L. This uses only elementary Chebyshev/Mertens estimates and the displayed Selberg weights.

## Average the singular factor in the preserved common shift

Every pairwise spacing is a positive affine function of u with nonzero slope and is at most 2sB on the allowed values; each such function takes its values injectively. Write F(n)=product_{p|n,p>s³}(1+s/p) and J=binom(s,2). For Z≥1, expanding its multiplicative divisor sum gives
```
sum_{n≤Z} F(n)^J ≤ Z · product_{p>s³}(1+((1+s/p)^J−1)/p) ≪ Z.
```
The implied constant is absolute: for p>s³ the exponent Js/p is bounded, and the logarithm of the last product is O(Js·sum_{n>s³}n^(−2))=O(1). Hölder over all J spacing pairs now sums the singular factor over u at cost O(sB), not a constant exponential in J. The number of u values in the error term is O(B).

Combining the shape count, sieve and translation average (B≤2L^(A+2)) gives the bounded-gap main term at most
```
H · s · 2^(O(s)+dk) · (C_ε s log(2s))^s P^k ·
       L^[(A+2)(d+P)−s].
```
The error term is H^(3/10) times exp(O_A((log L)^2))=o(H/L^A) in the stated physical range. For the main term log(P^k (C_ε s log(2s))^s)=O_(A,ε)(s log log L)=o(s log L). Also dk log 2≤0.07 k log L since d≤0.1 log L. With k≥2(A+2)(d+P+1), the negative power [(A+2)(d+P)−s] more than pays these losses and leaves at least L^(−A) for all sufficiently large X. The discarded starts contribute O(sH/B)=O(H/L^A). This proves the theorem.

The same proof works for any output family with an explicit bounded-box count, but the alphabet statement deliberately allows arbitrary symbol order. It does not turn a small-modulus residue alphabet into a small integer alphabet. It extends a genuine growing-depth region only to order log log X, far short of what would be needed to settle the unrestricted 6→2 collar or Gilbreath.
