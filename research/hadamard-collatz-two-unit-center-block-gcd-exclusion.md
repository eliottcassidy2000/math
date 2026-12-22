# Exact two-center Collatz block gluing: a gcd equality, not a phase match

2026-12-22. Follow-up to [unit-height block classification](https://github.com/eliottcassidy2000/math/commit/087cc2929f21e2950cd361c33be135edc4718931). This is a restricted periodic-word theorem; no claim of full Collatz cycle exclusion.

Let two accelerated blocks have maps (a x+c)/b and (d x+f)/e, with a,d powers of 3 and b,e powers of 2. Suppose both have integral affine centers: c=h₁(a−b), f=h₂(d−e). Set D₁=a−b, D₂=d−e, D=ad−be. The concatenation carry is C=dc+bf. Write g=gcd(D₁,D₂)>0. If h₁−h₂ has no prime factors except 2 and 3, and is nonzero, then

    gcd(|D|,C)=g.

Proof: C=h₁ D + (h₂−h₁)bD₂. Since D is odd and prime to 3, both b and the center difference are units modulo |D|. Thus gcd(D,C)=gcd(D,D₂)=gcd(dD₁+bD₂,D₂)=gcd(D₁,D₂). The primitive affine chart costs exactly |D|/g. This is one marked integer comparison; independently testing the two blocks would give zero defect.

A genuine signed integral periodic orbit with this two-block word exists iff

    |D| = g,

because g divides D, and cycle integrality is D|C. Exact equivalent coprime relation: with U=D₁/g, V=D₂/g, dU+bV=±1. Signs and positivity of the orbit follow by the constant sign carry equation; as always, cyclic repetitions may traverse a shorter orbit. If both factors are rising (a>b,d>e), then D=dD₁+bD₂ > g, so no such mixed-center cycle exists at ANY run lengths. The same applies when both are falling. Thus same-sign slope runs with distinct integral centers cannot close using just two centers. The case of equal centers is excluded from this claim.

## Apply to all four elementary unit-center words

On the plus rail the accelerated exponent words and shifts h are:

| mark | a/b | h |
|---|---|---:|
|1|3/2|1|
|2|3/4|−1|
|12|9/8|5|
|21|9/8|7|

All pairwise nonzero differences have prime factors only 2 or 3 (2,4,6,8). The minus rail negates every h. Arbitrarily repeating one mark changes a,b,C but preserves h. Consequently all two-run words built from distinct marks reduce to the gcd equality above. Both rising runs are excluded at every length. For one rising mark repeated m times and the sole falling mark repeated n times, set A=a^m, B=b^m, P=3^n, Q=4^n. The test is

    |AP−BQ| = gcd(A−B,Q−P).

This excludes any n except the two integers surrounding m log(a/b)/log(4/3), with n=1 handled separately. Indeed let n₀ be the first integer with AP<BQ. At n≥n₀+1, AP/BQ<3/4, so |D|>AP/3≥A (strict). At n≤n₀−2, AP/BQ>4/3, so |D|>AP/4≥9A/4>A when n≥2. Both contradict |D|≤A−B. For n=1, the falling block has |D₂|=1, so the unit-seam exponent classification forces the already known 1·2 word (or its cyclic rotation). The opposite ordering is the same cyclic word up to rotation.

## Exact finite search with unlimited falling-run length

Checked every m≤10,000 for both rising slopes, selecting n₀ by integer product comparisons, not floating logs. No need to truncate n at 10,000, since the analytic bound permits just the straddling values (and n=1 as above). The largest n₀ tested was 14,095 for 3/2 and 4,095 for 9/8. In 39,998 exact straddling-candidate checks, only (a,b,m,n,D,g)=(3,2,1,1,1,1) even satisfies the weaker inequality |D|≤min(A−B,Q−P). That is the known signed two-arrow negative cycle, with plus-rail fixed point −5. For both phases of 9/8 there are no survivors. No same-slope two-center word can close at any length; the search is for the opposite-slope case only.

Replay (Python exact integer pseudocode):

    from math import gcd
    for a,b in [(3,2),(9,8)]:
        A=B=P=Q=1
        n=0
        for m in range(1,10001):
            A*=a; B*=b
            while A*P > B*Q:
                P*=3; Q*=4; n+=1
            for j in range(max(1,n-1),n+1):
                p,q = (P,Q) if j==n else (P//3,Q//4)
                D=abs(A*p-B*q)
                if D<=min(A-B,q-p):
                    print(a,b,m,j,D,gcd(A-B,q-p))

Output: 3 2 1 1 1 1.

This sharpens a marked norm obstruction to a literal equality and shows what needs to be controlled next: for three or more alternating center stretches the carry is a sum of multiple weighted defects and cancellations can occur. No claim that arbitrary Collatz words admit this two-run form. The transition from two arms to three genuinely independent center changes is a concrete reason a one-dimensional carry test no longer suffices.

Connections:
* [Kaczynski's three-cell integer merge trade](https://github.com/eliottcassidy2000/math/commit/11186330010f3ade798366533ac191218d7f4701): the two-center determinant test is the exact seam residue; a third independently signed carry can cancel it.
* [Gauss's homogeneous polynomial center height](https://github.com/eliottcassidy2000/math/commit/48413df9c9d466459ebcb275010632c450659521): the denominator |D|/g from this theorem is the primitive cofactor height parameter at every degree.
* [Overlapping Ferrers ticket counterexample](https://github.com/eliottcassidy2000/math/commit/76e2472783c67c6b1011c0fbc7fdb9c8d880f987): separately free centers can incur nontrivial joint charge.
* [Deck action on mixed-clock Smith layers](https://github.com/eliottcassidy2000/math/commit/b344c4886a8515ca5e7a2efce974a010ddafe990): only relative center transport is charged here; a common center is a genuine common coordinate system.

For an unbounded proof one must turn the two surviving exponent candidates per m into a uniform exclusion or exploit the actual parity constraints to bound the number of center switches. Neither step has been established.
