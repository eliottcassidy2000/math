# The sharp separate-slot price of first-tail Witt rectification

For any prime p≥5 and any exponent e for which [the valuation-preserving S3 rectification exists](https://github.com/eliottcassidy2000/math/blob/9137d43be938e3e3d613f3c9b281726cdf2eb719/research/witt-equivariant-tail-rectification-all-primes-exponent-test.md), define

    d_p = 2 floor((p+1)/6).

There is a single equivariant rectification that transports every original rectangle of slot caps (M,N) into the rectangle

    ( M + d_p floor(N/p), N + d_p floor(M/p) ).

Neither coordinate of this universal bound can be decreased. The inverse rectification has the same sharp cost. As p grows the sharp linear multiplier on large equal caps tends to 4/3. This is a cost for head-only first-tail changes at depth two; it does not price second-tail changes, assert an absolute shtuka or identify the unrelated collar stretch with this one.

## Find the exact mixed degree

Use x,A for slot 1, y,B for slot 2, with weights 1,p in each slot. A shift is (A+F(x,y), B+F(y,x)). Put r=ceil((e−1)p/e). The target class is homogeneous of degree p. Asking that the y-degree of F be at most d is exactly asking that x^(p−d) divide F. The symmetric second shift then has x-degree at most d. Combined with the original three valuation conditions and equivariance, this is precisely the same rectification problem with the common thickness replaced by

    s = max(r,p−d).

Indeed F and its swap must be divisible by their corresponding s-th powers. Equivariance permutes the three *shifted* collapsing tails, so their diagonal correction is obtained by transporting F and is automatically divisible by (x−y)^s too. Conversely any rectification preserving these thicker ideals satisfies the two requested bounds. The proof in the linked rectification note applies for arbitrary thickness s: the carry class modulo the three line powers vanishes exactly when 3s≤2p+1, and averaging is available because p≥5. It follows that for every admissible e the least d is

    p−floor((2p+1)/3) = 2 floor((p+1)/6).

For p=6k+1 this is 2k and for p=6k+5 this is 2k+2. In both cases the extremal shift exists over the prime field itself. A concrete first-jet check: the reflection identity gives f(t)=f(1−t) for f(t)=F(1,t), while near t=0 the signed shear gives f(t/(t−1))−f(t) ≡ −t mod t², hence f'(0)=1/2. Thus the shift cannot be pulled back to a polynomial in its own slot alone, even at the first mixed digit. Directly solving the swap and shear identities with F restricted to monomials x^i y^(p−i), i≥max(r,p−d), reproduces this minimum for all 23 primes 5≤p≤97, at e=2 and every admissible e=3.

## Price every original rectangle

In x-degree with A weighted p, the substitution for A has degree p and that for B has degree exactly d_p. In the other slot the statement swaps. A monomial whose B-exponent is j can therefore increase its first slot weight by at most d_p j; there are at most floor(N/p) such factors. This proves the two bounds on all polynomials, independently of cancellations. For the lower bound in the first slot take x^M y^(N−pj) B^j with j=floor(N/p). Its image contains a nonzero leading x-term of first slot weight M+d_p j from the highest x coefficient of F(y,x)^j. With no B in this term it cannot cancel against terms still containing B. This works in characteristic p even when j is a multiple of p, since it is the power of a nonzero leading term, not a first derivative. Swap the two slots for the other extremum. The inverse uses −F, giving identical proofs. Any other admissible shift has mixed degree at least d_p, so the same extremal inputs certify the universal optimality.

This explains the cap loss as genuine and quantitative: it is carried by how many opposite-slot tail factors were present, not by total head degree or by the local valuation.
