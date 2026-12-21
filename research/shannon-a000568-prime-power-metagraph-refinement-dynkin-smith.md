# Prime-power refinement of outer tournament metagraphs

The [single-strip lexicographic theorem](shannon-a000568-single-strip-lexicographic-prime-power-read.md) gives a complete recursive partition of the marked-cycle outer diagonals. Width r has precisely states v_p(j) capped at floor(log_p r) for odd p<=r, in increasing prime-power bit order. Thus the full tower of these quotient states is now combinatorial, and its terms can be read independently of the enormous values of the outer diagonal itself.

When width r increases by one:
- If r+1 is not an odd prime power, the quotient has no new node.
- If r+1=p^a, exactly the nodes whose p-valuation is already a-1 (the previously open top bin) split into two: one with valuation a-1, one with valuation >=a. Each other node has exactly one child.
- Hence the node count grows from N to N*(a+1)/a, and N/a of the old nodes split. For a=1 every node splits. The ordering of children is the literal low-bit/high-bit order in the new last coordinate, thanks to the lexicographic theorem. Counts start 1,2,2,4,4,8,8,12,12,24,24,48,... over r=2,3,...,13; this is the marked outer-diagonal quotient, **not** the A000568 unmarked isomorphism class count itself.

A mixed-radix index can be computed without evaluating any tournament count. Scan the prime powers increasing. Whenever a bit is one, the preceding zero branch consists of the valuation exactly one below that prime-power threshold; the remaining choices at all the other primes are independent. Add their product (number of feasible suffixes under the zero branch). The index is the zero-based rank of the divisor state in the numeric strip order. This is an exact Ferrers-like refinement where the cut points are prime powers, not arbitrary partition rows. The storage budget for one final strip's state is ceil(log2 tau(L_r)) bits.

## Coherent root transfer and integral losses

On the multivariate polynomial state F_n of the earlier [Dynkin recursion](shannon-a000568-divisor-dynkin-recursion-low-digits-level11.md), define
```
X_j f(y)=2^((j-1)/2) * product_{d|j} y_d *
         f(y_d*2^phi(d) for d|j, y_d otherwise).
```
Then X_i X_j and X_j X_i are exactly equal: the extra cross exponent is gcd(i,j), symmetric. Consequently F_n is the coefficient of z^n in
```
exp(sum_{j odd} z^j X_j/j) acting on 1.
```
This is an operator Euler-type product before the scalar readout. Different cycle additions commute even if their scalar weights are not independent. It supplies the ordered-overlap coherence that the metagraph diagram needs, without assuming equality of globally unrelated charts.

For a finite set of odd lengths closed under divisors (e.g. divisors of L_r, or all odds <=r), the exact increment reads form the gcd matrix
```
G_{ij}=gcd(i,j)=Z diag(phi(d)) Z^t,  Z_{i,d}=1[d|i].
```
In a divisibility-compatible order Z is integral unitriangular. Thus the integral comparison form is equivalent over Z to the diagonal totients. In particular over Z/l^e the precise recoverable precision of each divisor state c_d is max(0,e-v_l(phi(d))) after Möbius inversion, and the invisible directions have sizes l^min(e,v_l(phi(d))). Over a full divisor box of M, this Gram matrix factors as the Kronecker product of the prime-power gcd matrices. It is a concrete Ferrers/Smith analogue of local torsion comparison.

At the first dyadic level, the entire quadratic exponent simplifies even more:
```
t(lambda) = binom(k,2) + sum_{p=3 mod4} sum_{a>=1} c_{p^a}  (mod 2).
```
Indeed phi(d)/2 is odd exactly for odd prime powers of primes 3 mod4, and c_d²=c_d mod2. Equivalently (-1)^t=(-1)^binom(k,2) chi4(product of cycle lengths), a literal quadratic-character readout of the Dynkin register. This is not a proof of quadratic reciprocity itself. It explains why the odd-cycle register first splits by exactly the two signs before additional powers of two or additional primes require more directions.
