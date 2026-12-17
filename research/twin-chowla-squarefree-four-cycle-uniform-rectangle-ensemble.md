# Average the rectangle width: denser primitive Chowla quartets, uniformly

In the [squarefree four-cycle construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c11f038e77cfc5ee745508e8f8d0f227160f9890/abstract-concepts/squarefree-dense-mobius-four-cycle-with-named-shores.md), fix an odd modulus q and a named root. Set q0=gcd(q,r), q2=gcd(q,r+2), s comparable to q0+q2, m=min(q0,q2). The previous bound fixed one width D and let the octave go to infinity. Two changes give a denser count: use a uniform squarefree sieve on the parameter, then keep *all* admissible widths, which can be recovered from the extremal starts.

**Result.** For any fixed eps,eta>0, the named root contains
```
 >>_(eps,eta) X/[q^(1+eps)(q0+q2)^2]
```
distinct four-start quartets in (X,2X], with all eight quotients squarefree and Möbius sign product +1, provided X is sufficiently large and
```
q (q0+q2)^3 <= X^(1/2-eta) sqrt(m).
```
For comparable shores this gives a uniform bound >> X/q^(2+eps) through q<=X^(2/9-eps') for any fixed eps'>0. For arbitrary shores a sufficient uniform range is q<=X^(1/8-eps'). This counts deterministic fourth-order dependencies, not two-point cancellation.

## Uniform gate count at a fixed width

Use the source rectangle with u=Cq0, v=2Cq2, s=u+v and D in [2s,3s]. For sufficiently large s its four-denominator sieve supplies >>_delta s^(1-delta) admissible values of D, for every delta>0. The bounded s cases can be supplied with one admissible D of size O(s); lowering the uniform constant absorbs them. For each such D the parameter t lies in a single CRT progression with period L << q s^4, and its admissible octave interval has length comparable to sX. Consequently the j-interval after t=t0+Lj has length T >> X/(q s^3). The eight quotient forms F_i(j) have positive values O(X/m) there, and the cited local calculations give total density >>_delta q^(-delta).

For p|L retain those local filters exactly. Their exclusion sets are unions of at most eight classes mod p or p². Inclusion-exclusion costs at most 256^omega(L) residue counts and only X^o(1), since L is polynomial in X. For p not dividing L each F_i has p-unit slope. Truncate the square-divisor expansion of each F_i, for squarefree e coprime to L, at e<=Z=X^z with a fixed small z>0. The total replacement error for the product is
```
 O_delta( X^delta (T/Z+sqrt(X/m)) ).
```
Indeed a truncation error requires e>Z with e²|F_i(j); the unit slope gives at most T/e²+1 such j for each e. The upper endpoint O(X/m) bounds e. The product of the divisor-function envelopes costs at most X^delta for any fixed delta>0. Counting inside the truncated expansion incurs O_delta(Z^8 X^delta) endpoint error: the tuple of e_i contributes at most one residue class modulo lcm(e_i)^2, and the local filters at p|L are coprime to it. Extending its density series back to infinity costs O_delta(T Z^(-1+delta)), by grouping tuples according to their least common multiple and using the bound tau(l)^8 on their number.

By the range hypothesis, T >> X^eta sqrt(X/m). Also m<=sqrt(q), and q is below a fixed power <1, so T is at least a fixed positive power of X. Choose z sufficiently small and then delta smaller still, so all errors are power smaller than T times the lower bound on its local density. This proves the uniform count >>_delta X/[q^(1+delta)s^3] for each admissible D.

## The minimum and maximum starts recover D

For the four edges use a_i=-2iv, d_ij=D+iv+ju and n_ij+2=(t-a_i)/d_ij. When X is large in the stated range, the maximum start is n00 and the minimum is n11. In fact a larger denominator changes t/d by >> X/s for a unit change, whereas -a_i/d is bounded. The denominators are distinct: u=v would require the odd number q0 to equal 2q2. Write A=n00 and B=n11. Then
```
D (A+2)=t,      (D+s)(B+2)=t+2v,
D(A-B)=s(B+2)-2v.
```
The unordered quartet determines A,B, hence D and t. No two widths or parameter values can contribute the same quartet. Sum the uniform count over >> s^(1-delta) widths and use s<<q together with a sufficiently small delta relative to eps. Finally the repeated endpoint factorization makes the product of the eight quotients a square, so the eight nonzero Möbius signs multiply to +1.

The main gain is a counting distinction: a free rectangle width is not a redundant parameter. Its contribution persists even after forgetting the labels of the four starts.
