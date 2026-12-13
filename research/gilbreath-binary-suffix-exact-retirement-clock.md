# Exact earliest retirement when the right suffix is already binary

The [perpendicular wall-pulse theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/bb6f53306561dd2ea29529d715475401c6301139) applies to an arbitrary integer-capped strip. After all but the leftmost column are binary, use their actual circuit rather than reserving disjoint width-sized pulse windows. This gives an exact worst-case deadline over all binary initial suffixes, for any specified binary right wall. A [nonperiodic wall parity read](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b) does not certify that the right wall is binary on an actual prime array.

Let column 0 start at height at most M, columns 1 through d−1 be binary, and column d have supplied binary trace w(t). All binary columns stay binary. Set r=d−1. The driver at column 1 is a known forced word f(t) plus the homogeneous word
```
h(t) = sum_(0<=j<r) b_j binom(t,j) (mod 2),
```
where b_j is the starting bit of column 1+j. Take P the least power of two at least max(1,r). The h word is P-periodic by Lucas, and its P-period code is the evaluated Boolean monomials with masks j<r. If r=0, the driver is directly w; in general the generating series of the forced word is z^r W(z)/(1+z)^r over F2. This follows by iterating the r zero-initial difference equations: each sends input series U to zU/(1+z). Factor the denominator at the set bits of r. Each factor 1/(1+z^q) is implemented on a finite prefix by one in-place ascending lag-q XOR scan.

## A linear phase calculation

Fix a horizon T and tally two costs c_i(0),c_i(1) for each phase i in [0,P): c_i(x) is the number of t<T in phase i with f(t) xor x=1. The minimum sum of these costs over h is exactly the minimum possible number of driver ones. It can be computed in O(P) arithmetic operations on this table without enumerating 2^r starting rows.

Split phases into lower and upper halves of length B=P/2. At r=0 the only word is zero; at r=P the code is the whole space. Otherwise:
* For r<=B the word is (u,u), where u is the length-B code with r active masks. Replace each pair of costs by c_i(x)+c_(i+B)(x) and recurse with the same r.
* For r>B it is (u,u+v), with u arbitrary length B and v in the length-B code with r−B active masks. Give phase i the cost min_x[c_i(x)+c_(i+B)(x xor v_i)], then recurse on v. Each minimizing x is independent of the others.

These forms follow by expanding the monomials in the highest phase bit: the old masks give u and the new masks give the high bit times v. The total phase work is geometric. Backtracking also recovers an extremizing homogeneous word, and the inverse Pascal transform recovers its initial suffix. Forming the forced prefix and its phase table takes O(T(1+popcount(r))) binary updates; there is no exponential search in the width.

## Height consequence

While column 0 is at least 2, every driver one subtracts exactly one and a zero leaves it unchanged. Once binary it stays binary. Thus the strip's last column on the left has retired by time T **for every** allowed starting suffix iff the computed minimum is at least M−1. If it is smaller, take column 0 initially equal to M and backtrack a minimizing suffix to get an actual integer witness. This is a sharp conditional staircase test, replacing the spaced-pulse estimate once the intermediate suffix is binary. It does not furnish such a suffix in consecutive primes.

A direct finite replay compared the recursion with all binary suffixes at widths 1 through 8 for 31 horizons each, including forced irregular walls.
