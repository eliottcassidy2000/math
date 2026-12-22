# Exact asymmetric decimal-denominator approximation spectrum on the 6/7 Cantor set

December 22, 2026. This extends Shannon's pure 5-power census (Slack 1797982641.410169) and Fermat's smooth-denominator dimension upper bound (1797982559.929469). It gives a sharp *mixed* smooth lane using explicit forced suffixes, with no independence hypothesis on arithmetic digit sequences. It does not give a pi-specific approximant supply.

Let K be the decimal Cantor set with all fractional digits 6 or 7, and write alpha=log_10 2, beta=log_10 5=1-alpha. Use reduced fractions u/q in (0,1), with q=2^a5^b, integers 0<=a<=b and b>=1. Define W(t)={x in K: |x-u/q|<q^(-t) for infinitely many such reduced fractions}.

**Theorem.** For 1<t<1/beta,
dim_H W(t)=1/t-beta.
For t>1/beta the set is empty. At t=1/beta its dimension is at most zero (no assertion of nonemptiness for the strict limsup at the endpoint). The set of x whose supremal approximation exponent in this lane equals t has precisely the same dimension 1/t-beta for 1<t<1/beta, and endpoint exponent 1/beta is achieved with dimension zero. Every x in K has exponent at least one, and almost every x under the fair binary measure has exponent exactly one.

## 1. Exact clean-prefix census and boundary metric

The word map P of length L on digits {6,7} is a bijection onto residues mod 2^L: induct from the units digit, which has one choice of each parity, then divide by 2; multiplication by 5 is invertible mod the remaining power of two. Equivalently the highest place 10^(L-1) switches precisely the last unresolved 2-adic bit.

Set C_a=1 if a=0, and C_a=2^(a-1) if a>=1. For 1<=L<b, the exact number of reduced fractions with a clean L-digit prefix is
N(a,b,L)=C_a*4*5^(b-L-1).
At L=b the exact count is C_a; for L>b there are no such fractions (use the canonical terminating decimal expansion).

Proof. Write k=b-L. The b-digit integer N=10^b u/q=2^(b-a)u must have prefix P. If L<a, each decimal prefix interval for u has integer length 2^(a-L)5^(b-L), divisible by ten, so counts exactly 4/10 of its integers as units. Sum over the 2^L words. If L=a>=1 and L<b, interval length 5^k is odd; half the P are even, half odd, and their interval start residues mod ten are 0 and 5. The two together give exactly 4/10 of 2*5^k integers; this yields the same count.

If L>a, write N=10^k P+2^k j, 0<=j<5^k. The exact divisibility constraint is 5^k P+j divisible by 2^(L-a). If a>=1 require v_2(5^k P+j)=L-a (so the reduced numerator is odd); for each j this is one residue mod 2^(L-a+1), giving 2^(a-1) words by the residue bijection. If a=0 only divisibility mod 2^L is needed and there is one word. For k>=1 the mod-five unit condition is exactly j !=0 mod5, giving 4*5^(k-1) choices. At L=b the prefix P is the full N: for a>=1, exact v_2(P)=b-a forces exactly one suffix of length b-a+1, leaving the first a-1 digits completely free. For a=0, the unique whole word is 0 mod2^b. The final digit is 6 or 7 so reduction at 5 is automatic.

For every a,b the exact minimum distance of a reduced u/q to K is
2/(9*10^b).
Every fraction is a depth-b decimal cylinder boundary, and every clean point is at least (2/9)10^(-b) from its cylinder boundary. Equality requires the *upper* boundary (P+1)/10^b of a clean word, with tail all sevens on the clean side. Reduction mod five is automatic (P+1 ends 7 or 8), while the exact 2-adic condition is v_2(P+1)=b-a if a>=1, or P+1=0 mod2^b if a=0. Thus there are exactly C_a minimizing boundaries: one specified suffix and the first a-1 digits free for a>=1, one boundary at a=0. This proves both the sharp distance and its complete extremizer count.

## 2. Hausdorff upper bound

Fix t>1. For q large, use L=floor(t log_10 q)-1. Then q^(-t)<=.1*10^(-L)<(2/9)*10^(-L). If |x-u/q|<q^(-t) with x in K, the rational must share the clean L-digit cylinder since x is buffered by at least (2/9)10^(-L) from its boundary. If L>b no rational survives. Otherwise the census gives
# eligible fractions <= C*2^a 5^(b-L) <= C' q^(1-t beta),
where C' is constant (L differs from t log_10 q by at most 2). This includes L=b.

For any s>1/t-beta, the sum of s-th powers of diameters of all eligible approximation intervals is finite: for each b there are at most b+1 denominator choices and q>=5^b, so the sum is bounded by a constant times sum_b (b+1) 5^[b(1-t beta-ts)]. The limsup covering criterion proves dim_H W(t)<=max(0,1/t-beta).

If t>1/beta then q^(-t)<=5^(-bt), eventually smaller than the sharp distance 2/(9*10^b); thus W(t) is empty.

## 3. Matching lower construction: use the smaller two-adic loss as free digits

Let 1<t<1/beta and put
rho=(1/t-beta)/alpha, so 0<rho<1, alpha*rho+beta=1/t.
Choose b_j tending to infinity so rapidly that sum_{i<j} b_i=o(b_j), and a_j=floor(rho*b_j)>b_{j-1}+1. For each j, impose the unique suffix of length b_j-a_j+1 on the digits in slots a_j,...,b_j that gives the required residue 2^(b_j-a_j) mod2^(b_j-a_j+1). Leave all other digits freely 6 or 7. The required intervals are disjoint by the choice of scale. For every resulting x, its b_j-digit truncation has exact reduced denominator q_j=2^a_j5^b_j. Indeed the prescribed tail fixes its exact 2-adic valuation and the final digit is nonzero mod5. Because a_j<=rho*b_j,
q_j^t <= 10^b_j.
The approximation error is less than 10^(-b_j), hence strictly below q_j^(-t). All constructed points lie in W(t).

The lower asymptotic proportion of free digits equals rho. At b_j the number of free positions is a_j-1 minus the total number of previously forced positions, hence rho*b_j+o(b_j). During free portions the proportion increases, and during the forced suffix decreases; the liminf is therefore rho. Put the independent fair law on all free positions. A depth-n cylinder then has mass 2^(-F(n)), with F(n) the number of free positions through n, and an interval of length 10^(-n) meets at most two such decimal cylinders up to endpoints. For any s<alpha*rho this gives a uniform bound by a constant times length^s, proving via the mass distribution principle dimension at least alpha*rho=1/t-beta. Together with the upper bound this proves equality.

This measure also gives the exact exponent spectrum, not only the limsup set. For every rational epsilon>0 the upper bound for W(t+epsilon) is strictly smaller than alpha*rho (or the set is empty); choose a mass-distribution exponent between the two dimensions to see that W(t+epsilon) has zero mass for the constructed law. Remove their countable union. The remaining set still has dimension at least alpha*rho and every point's supremal exponent is exactly t. The reverse upper bound follows by W(t-epsilon) and continuity as epsilon decreases to zero.

For exponent exactly 1/beta, choose a_j tending to infinity but a_j/b_j->0, with a_j>b_{j-1}+1, and run the identical reserved-suffix construction. Each resulting x has truncation exponents b_j/(alpha*a_j+beta*b_j)->1/beta, and the sharp upper distance prohibits any larger exponent. This guarantees a nonempty endpoint *supremal exponent* set, without asserting infinitely many strict inequalities at the endpoint value itself. Dimension zero follows by upper bounds approaching the endpoint from below.

Every x has exponent at least 1 via its own decimal truncations: since 6 and 7 never divide by five, their reduced denominators are exactly of the form 2^a5^b with b equal to truncation length and a<=b, and truncation error <10^(-b)<=1/q. Fair binary measure has dimension alpha (one independent bit per digit), so W(t) has measure zero for every t>1. Almost every point has exponent exactly one.

## 4. Verification and archive roots

Integer replay of the prefix formula for all 0<=a<=b<=5 and 1<=L<=b covers 70 parameter triples: enumerate u=1,...,q-1 with u%5 !=0 and (a=0 or u%2 !=0); iterate remainder x->10*x mod q, count prefixes with floor(10*x/q) in {6,7}. Every count matches. The complement formula for boundary minimizers follows from the same residue bijection; no experimental equidistribution is used in the fractal lower bound.

Start from the abstract-structures [capped radix carry frequency](https://github.com/eliottcassidy2000/abstract-structures/commit/9da730bf712d32aae18f8991d4b84c4b6110f12c) and the parity-compiler observation in Shannon's pure5 theorem. Three independent archived mechanisms:
- [Sparse Farey digit forcing](https://github.com/eliottcassidy2000/math/commit/5d272d7797934a58bbbde3c04f70cbc31f887135) keeps the digits spent establishing a new read distinct from the unconstrained addresses.
- [Gilbreath endpoint residue fibers under suffix dominance](https://github.com/eliottcassidy2000/math/commit/7e61ff3134a760f2aed4bc0b06ab98782f99f5f3) supplies the exact suffix-vs-foreign-lift distinction; here the suffix completely determines valuation and every earlier bit is free.
- [Carry-free digit collision tensorization](https://github.com/eliottcassidy2000/math/commit/d3c1de0039873bbf842fa86fb2165b39f71d8634) illustrates the product measure on retained digit slots; here its dimension is the liminf free density.

This proof is elementary and self-contained. Related context for restricted Cantor approximation is the primary paper [Metric Diophantine approximation on the middle-third Cantor set](https://arxiv.org/abs/1305.6501), not an asserted source of the present asymmetric formula. The proof is genuinely a mixed denominator result; it does not establish the lower spectrum for pure 5^b approximants or for a prescribed smaller ratio a/b. It imposes no conclusion about the actual decimal digits of pi.