# Uniform integer control for transversal prime banks without cheap covers

**PROVED**, for a prime-bank transversal family. This is an activated
integer bound, unlike the exponentially small Haar bounds alone.
It treats a family of the type used as a hostile in the
[sprinkled tag threshold](https://github.com/eliottcassidy2000/math/commit/fab406bb1c67265292d1236cead1b0a0370a14fe)
and is separate from the
[matching-packet obstruction](erdos25_unbounded_prime_packets_matching_counterexample_20261210.md).

A block has n disjoint nonempty finite prime banks S_i. Each prime
p in a bank has one arbitrary fixed residue r_p. Include all
transversal rules: pick one prime from each bank, impose all of
their marks, and activate the resulting class only at its product.
Assume each prime is greater than 100, and the reciprocal sum
λ_i of each bank lies between 1 and 1.01. For all sufficiently
large n and **every** X>=1, the proportion of integers ≤X hit
by the block is at most exp(−c n), for an absolute c>0.
Across disjoint blocks with summable exp(−c n), the union has
natural density equal to the unactivated Haar mass.

Yet every mixed subpacket cover of a single block costs at least
one. Indeed choose an independent formal transversal by selecting
p in bank i with probability (1/p)/λ_i. Every admissible subpacket
has inclusion probability at most its reciprocal-product cost.
A cover contains one such subpacket in every formal transversal,
so its costs sum to at least one. Banks with these conditions
exist by divergence of prime reciprocals (use primes >100 and
stop just after reciprocal sum reaches one).

## 1. Activation forces many small-prime hits

Let k=floor(n/50) and Y=X^(1/(6k)); assume n>=100, so k>=1.
If there is any activated hit, then X>=2^n, and for each hit
a witnessing transversal has product <=X. Fewer than 6k of its
primes can exceed Y, as 6k such factors would have product >X.
Thus every hit belongs to at least n−6k of the events
“some prime <=Y in this bank matches its mark.”

Choose a uniformly random k-set of banks. Conditional on an
activated hit, the chance that *all* chosen banks have such
small-prime hits is at least
```text
((n−6k−k+1)/n)^k ≥ 0.86^k.
```
It remains to bound the average proportion of integers satisfying
all k small-prime bank events. The chosen sets do not have to use
independent bank-events at the integer cutoff.

## 2. Fixed low-degree upper bounds keep the rounding error small

In bank i, for x an integer, let R_i(x) be its number of matched
primes <=Y, and set
```text
U_i(x) = R_i(x) − C(R_i(x),2) + C(R_i(x),3).
```
This is nonnegative and at least the indicator of a nonempty
match: for R>=1, the difference is C(R−1,3).
On Haar space its mean is e_1−e_2+e_3 for the truncated
reciprocal list, with e_j elementary symmetric sums.
Writing λ for its sum, the mean is at most
```text
λ − λ²/2 + λ³/6 + (1/2) sum_p 1/p² < 0.7 .
```
Indeed λ<=1.01, the cubic expression is increasing, and the
last sum is bounded by λ/100. Distinct banks are independent
under Haar. Therefore the Haar mean of the product over
any k chosen banks is at most 0.7^k.

Now expand that product as a signed sum of CRT cylinders.
Each bank contributes at most 3Y³ terms and every resulting
cylinder uses distinct primes. Its count on [1,X] differs
from X times Haar mass by at most one. Thus the integer
mean of the product (normalized by X) is at most
```text
0.7^k + (3Y³)^k/X = 0.7^k + 3^k X^(-1/2).
```
The indicator of having hits in every chosen bank is bounded
by this nonnegative product pointwise. Average over the
random k-set and divide by 0.86^k. The first resulting term
decays exponentially in n because k≥n/100; the second
does also using X>=2^n and k<=n/50. This proves the uniform
bound. The no-hit case requires no estimate.

For each finite block its activated set is periodic after a
finite initial range; its natural density equals the
unactivated Haar mass. The same uniform upper estimate also
bounds that Haar mass by taking X to infinity. Summing the
uniform bounds over blocks controls both integer and Haar tails.
Finite block unions then give the asserted natural density.

## Scope

The product cutoff is used to bound the number of large matched
primes, while the auxiliary random choice of k banks avoids a
binomial loss when exploiting that information. No cheap
divisor-face cover is used. Marks may alternate between 0 and 1
without affecting the argument. The next section replaces the numerical upper limit by any fixed bound
and includes the matching subfamilies.

## 3. Any bounded bank mass, including matching constraints

The uniform bound exp(−c_B n) holds whenever every bank has
reciprocal mass at most a fixed B. It holds also for **any
subfamily** of the transversal rules, keeping their respective
product activations. No lower bound on bank mass is needed for
the integer estimate; lower bounds were used only for the cover
hostile.

Choose an odd fixed d such that B^(d+1)/(d+1)! ≤ exp(−2B)/2.
Replace U_i by the degree-d alternating binomial sum
sum_(j=1)^d (−1)^(j+1) C(R_i,j). It bounds the hit indicator
from above, and differs from it by at most C(R_i,d+1).
Haar avoidance for one bank is at least exp(−2B),
because each reciprocal probability is at most 1/2 and
log(1−u)≥−2u on that range. The Haar mean of the upper
polynomial is thus at most ρ=1−exp(−2B)/2<1.

Choose a constant δ>0 small enough that
β=1−(2d+1)δ>ρ and δ log(d/β)<(log 2)/4.
Use k=floor(δ n), Y=X^(1/(2dk)).
Every activated witness has fewer than 2dk primes exceeding Y.
The probability a random k-set of banks lies among the
small-prime hits is at least β^k. Expanding the degree-d
products gives integer mean at most ρ^k+d^kX^(-1/2),
because each bank supplies at most dY^d terms. Divide by β^k
and use X>=2^n as before. Both terms are exponentially small
in n, uniformly in X; the finitely many n with k=0 may
simply be kept as a finite prefix.

For the actual mixed matching construction, regard all cell
pools in one left row as one bank. If the reciprocal sum
of every cell pool is in [4/n,5/n], then the row bank mass
is at most 5 and every matching packet uses exactly one prime
in each row bank. The same bounded-mass property holds for
the [first-activation pool construction](erdos25_unbounded_prime_packets_matching_counterexample_20261210.md):
each cell has hit probability <=5/n, so its reciprocal sum
is at most −log(1−5/n), which is at most 8/n for n>=16.
Thus its matching rules form a transversal subfamily with
B<=8. No new combinatorial estimate on actual perfect matchings
is needed for the upper tail. Taking the exponentially increasing
blocks from that construction now proves natural density for
the **mixed matching hostile itself**, despite the impossibility
of cheap mixed subpacket covers. This remains a restricted
family result, not unrestricted Erdős #25.
