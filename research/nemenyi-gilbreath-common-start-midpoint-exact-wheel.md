# Unequal Gilbreath arms: count the simultaneous start by odd midpoints

The [equal-arm common-phase result](https://github.com/eliottcassidy2000/math/blob/02edc63635b8bc3eae065eaf8a874c8746ee083d/research/riemann-gilbreath-both-signs-common-start-obstruction.md) determines the number of common starts at a specified gap. Here is a summed count, valid also for unequal arms. The [one-sign pencil count](https://github.com/eliottcassidy2000/math/blob/161ea00f177e7bae4f3ddbcb6e4718ccf9ec4e0b/research/riemann-gilbreath-saturated-impulse-joint-wheel.md) is the comparison baseline.

Let p be an odd prime, with arm lengths m,n<p and m+n≥p. For fixed e nonzero mod p, count pairs (a,t) of nonzero a and any t so that all sites
    t+2ia on the first m indices; t+2ia±2e on the next n indices
are nonzero for *both* signs, with the *same* t. Put A=p−m, B=p−n. The exact count is

    sum min(s+1, 2B−1−s),
    over odd s in [0,2B−2] ∩ [2B−p, 2(A+B−1)−p].

Add p−3 if a=0 is also allowed. If e=0 mod p there are no nonzero-gap solutions and p−1 zero-gap solutions in this length range.

## Midpoint proof

Write x=−t/(2a), z=e/a. The allowed complement of the first arm is U=[m,p−1]; the complement of the unshifted second arm is V=[m+n−p,m−1]. We require x∈U and x±z∈V. Translate the two complements so V=[0,B−1] and U=[B,B+A−1]; this does not change the midpoint relation. As (a,t) varies, (x,z) ranges bijectively over all x and all z≠0. The ordered endpoint pair (y,w)=(x−z,x+z) determines x and z since 2 is a unit. Its integer sum s is between 0 and 2B−2. If s is even its midpoint lies in V and cannot be used. If s is odd the modular midpoint is (s+p)/2 when s<p; when s≥p it is (s−p)/2, again in V. Thus the test is exactly s odd and 2B≤s+p≤2(B+A−1). The upper bound already forces s<p. For each eligible s the number of ordered endpoint pairs is the triangular coefficient in the formula. Oddness ensures distinct endpoints and hence z≠0.

For equal arms L=8, p=11 has no nonzero-gap shared starts, despite the one-sign count of nine. At p=13 there are ten nonzero-gap shared starts, versus 25 for one sign; allowing a=0 adds ten and eleven respectively. Exhaustive direct replay verified 4,794 choices of prime, m,n and nonzero e through p=31. The missing midpoint corresponds exactly to an integer carry invisible to the single-arm projection; compare the [finite parity-carry register](https://github.com/eliottcassidy2000/abstract-structures/blob/0c8fca1813d0342ad0fc7e50548c8fafcf1bd1ff/abstract-concepts/filtration-sum-reflected-capacity-and-parity-carry.md), without identifying the readouts.

At p=3 and e a unit, arm lengths at least three force zero slope and then no common start, as in the equal-arm obstruction. Counts at other primes can still distinguish finite wheel costs when 3 is expressly exempted. They are necessary local conditions, not an existence theorem for consecutive primes or a proof of Gilbreath.
