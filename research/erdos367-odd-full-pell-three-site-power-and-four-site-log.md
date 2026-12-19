# Erdős #367 at odd full thresholds: a three-site exponent and four-site log gain

This answers one part of the odd-threshold question left by [Shannon's uniform even construction](https://github.com/eliottcassidy2000/math/blob/d7e4dc40f66496636123f2cc0fb43304a488e376/research/erdos367-even-full-pell-log-gain-all-thresholds.md). Let r>=3 be odd and B_r(m) denote the product of the full prime powers of m whose exponents are >=r. Write
```
gamma_r = 1 + (r+1)/r² = r/(r-1) − 1/[r²(r-1)].
```
There are infinitely many starts n with a three-site product at least c_r n^gamma_r. For four or more sites the same exponent admits an extra factor log n. This is an explicit near-exponent result; it does not recover the missing 1/[r²(r-1)] or improve a competing full-power theorem.

## Use both neighbors, not two factorizations of one neighbor

Put r=2s+1, v=(x+1)/2, and use the odd-sample majority polynomial
```
P(x)= 2 sum_(i=s+1)^r binom(r,i) v^i(1-v)^(r-i) - 1.
```
It has degree r: its derivative is r binom(r-1,s) [v(1-v)]^s. Its endpoint orders are exactly s+1 at P(-1)=-1 and P(1)=1. At integral v, v^(s+1) divides P+1 and (v-1)^(s+1) divides P-1. For N=P(x)^r, oddness of r gives these divisibilities in N+1 and N-1 **separately**. Since P(x) can have negative leading coefficient (and hence N negative), use N=|P(x)|^r; the two neighboring factors then merely exchange roles. We can equivalently choose F(x)=epsilon P(x), where epsilon makes its leading coefficient positive, and take N=F(x)^r for all sufficiently large positive x.

Choose X>1 with X=1 mod 8, let D=X²-1 and alpha=X+sqrt(D), and form x_j+y_j sqrt(D)=alpha^j. Write R for the product of the odd primes dividing D. Along j divisible by R, all odd primes of D divide y_j, by the binomial coefficient of sqrt(D) modulo those primes. Also D is divisible by 16. Hence every prime in
```
v_j(v_j-1) = (x_j²-1)/4 = D y_j²/4
```
appears to exponent at least two, and the two factors are coprime. Raising each to s+1 makes it r-full. Together with the center r-th power, the three-site product is at least N [v_j(v_j-1)]^(s+1), which is comparable to N^gamma_r since N is comparable to x_j^(r²).

## Add the logarithm at the fourth site

For the right-hand site N+2, the polynomial F(2v-1)^r+2 has value 1 or 3 at v=0. By taking v arbitrarily large in a progression divisible by sufficiently high powers of the finitely many primes <=max(3,r), these small-prime valuations remain exactly those of the endpoint constant. Some odd p>max(3,r) therefore divides a value. At the resulting root x_* mod p we have x_*≠±1, F(x_*)≠0, and the derivative of F(x)^r+2 is nonzero.

Now choose the Pell seed after this root, as in Shannon's orbit-switching step. In the quadratic F_p algebra with Delta=x_*²−1, let d be the order of x_*+sqrt(Delta). It divides p−1 or p+1, so is prime to p. For the arithmetic polynomials (X+sqrt(X²−1))^d=T_d(X)+U_(d−1)(X)sqrt(X²−1), we have T_d(x_*)=1 and U_(d−1)(x_*)=0 mod p, and U'_(d−1)(x_*)=d/Delta mod p. To see the derivative, differentiate the difference of (X+sqrt(X²−1))^d and its inverse; at the marked root both are 1, and their logarithmic derivatives are d/sqrt(Delta) and −d/sqrt(Delta) respectively. Thus avoid the unique lift mod p² making U vanish again. Impose X=1 mod 8 and X=0 modulo every odd divisor prime of d. CRT allows these alongside the chosen p² residue and ensures gcd(d,R)=1; also p does not divide R.

Use j=j_0+dR u with j_0=1 mod d and j_0=0 mod R. In the resulting Pell ring alpha^(dR)=1+p h sqrt(D) mod p² with h a unit and x_j=x_*, y_j=1 mod p. Moving u by b p^(ell-1) changes x_j by D h b p^ell modulo p^(ell+1), via the sqrt(D) coefficient of alpha^j. Hence the simple root lifts one digit at a time; least reps give j=O_r(p^ell). The indices tend to infinity since N_j+2 is positive and fixed at any bounded j. Thus p^ell divides N_j+2 and exceeds a constant times log N_j. For ell>=r the fourth site contains this r-full part. Set n=N_j−1.

## Why this particular odd bridge loses power

In the polynomial endpoint strategy with only guaranteed squares from the Pell factor, each endpoint multiplicity must be at least ceil(r/2)=s+1 to make every named square factor r-full. For endpoint orders a,b the derivative already has vanishing orders a−1 and b−1, forcing degree at least a+b−1. The contribution from these two named factors, on top of a center r-th power, therefore has exponent increment at most
```
(a+b)/(r(a+b-1)) <= (r+1)/r².
```
This is an obstruction for that **specific square-and-two-flat-endpoint mechanism**, not an upper bound for #367. To get the exact target with odd r, one must keep additional multiplicity at at least one smaller endpoint, or use a different source of a full neighbor factor. This is where a mere phase change in the Pell index does not suffice.
