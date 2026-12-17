# The minus rail has no pre-drop one-hop double-square join

Use the positive-magnitude shortcut for the negative Collatz rail: an odd m maps to (3m−1)/2, and an even m maps to m/2. Let n be the seed and v>n a named landing strictly before its first height drop. Ask for a smaller square source z with a **fresh** incoming edge into v, with n+v also square.

**There is no such one-hop witness on the minus rail, for any seed.** This contrasts with [the plus-rail construction at n=16783](https://github.com/eliottcassidy2000/math/blob/85fc9d34424861fd0ed36af25eea8ceac54fde9b/research/littlewood-collatz-penultimate-cooling-joint-square-gate.md), not just in the mass of the local test but at the very existence of a pre-drop example.

## The sign changes the location

The even inverse 2v is not smaller than n. Hence the main incoming edge is even, and a fresh inverse capable of being smaller is z=(2v+1)/3. At the last preceding odd u, write 3u−1=2^e w with w odd. The cooling landings are v=2^(e−1−r)w, r=0,…,e−1, where r counts halvings following the odd shortcut. At r=0 the odd inverse is already occupied. At r≥1 it exists precisely for r even, by reducing 2^(r+1)v=3u−1 modulo 3. Since z is odd, its 2-adic square test is z≡1 mod8, or v≡1 mod4. This puts the witness at the **terminal odd site**, giving e odd and e≥3. On the plus rail the corresponding local gate picked the penultimate even site instead.

The chord n+v is even for an odd seed. Being square forces n+v≡0 mod4 so n≡3 mod4. But such a seed has an even first image and its second image is (3n−1)/4<n. The first landing has an odd incoming edge and cannot host the fresh smaller odd inverse. There is thus no eligible landing before the first drop. An even seed drops immediately, and n=1 has no higher landing.

The underlying local gate is not empty after discarding the first-drop mark. Fix a t-step parity cylinder with t≥2 and pin its terminal u odd. The seed mod4 is fixed and u is Haar-uniform on the odd 2-adics. For n≡3 mod4, conditional on e, w is uniform odd, so w≡1 mod4 with probability 1/2. Conditional on this last congruence, n+w is uniform in 4Z₂ and has square probability 1/6. Thus the total mass before imposing height or history is (1/12)·(2^−3+2^−5+⋯)=1/72. It is exactly zero after retaining the pre-drop requirement. No assertion about the occurrence of post-drop integer square pairs follows from that mass.

## One limited two-hop result

At a landing above n the only two-step reverse word that can give a smaller source is OO: any word with a doubling has slope at least 4/3 and a nonnegative offset on this rail. It gives z=(4v+5)/9, necessarily with v≡1 mod9. Retain the first cooling of a pure initial odd run of length t≥1 ending at its last odd u. Since u≡1 mod3, at the terminal v, the congruence 2^e v=3u−1 forces e≡1 mod6. At a preceding even cooling site the same condition instead reads r+1≡1 mod6. In either case the only possible site through seven total divisions of 3u−1 is after **seven** divisions: after just one the incoming edge is already odd. The site after seven divisions need not itself be terminal; the algebra below tests either case.

Pin u odd by writing n=2^(t+1)j+1, so u=2·3^t j+1 and the candidate is v=(3^(t+1)j+1)/64. With j≥1 the inequalities v>n and (4v+5)/9<n force t=10 or 11, exactly. Put J=3^(t−3), D=2^(t+7)+3^(t+1). If z=B² and n+v=C² then 16B²=3^(t−1)j+9, forcing B=3b. Eliminating j gives

    4J C² − D b² = −J − 2^(t+3).

At t=10 the prime 308219 divides D and makes (−J−2^(t+3))·4J a nonsquare. At t=11 prime 421 does the same. The following verifies the cutoff and both Euler tests with exact integers.

```python
from math import isqrt
def bounds(t):
    return 3**(t+1)-2**(t+7), 3**(t+1)-144*2**(t+1)
assert bounds(9)[0]<0 and bounds(10)[0]>63
assert bounds(11)[1]<0 and bounds(12)[1]>63
# The normalized exponential 3^(t+1)/2^(t+1) grows strictly.
for t,p in [(10,308219),(11,421)]:
    J=3**(t-3); D=2**(t+7)+3**(t+1); N=-J-2**(t+3)
    assert all(p%d for d in range(2,isqrt(p)+1))
    assert D%p==0 and pow(N*4*J,(p-1)//2,p)==p-1
```

The two-step exclusion is limited to the stated pure initial cooling and first seven divisions. It does not rule out longer cooling or mixed forward prefixes. The one-step exclusion needs neither restriction.
