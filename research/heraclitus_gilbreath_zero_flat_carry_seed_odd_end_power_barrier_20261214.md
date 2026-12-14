# The depth-66 odd-end carry seed is optimal

**PROVED** for the zero-flat, single-source Pascal carry model. Extend [Cauchy's seed amplification at depth 2N+2](https://github.com/eliottcassidy2000/math/blob/a4f121545172d428d7aaa74fd6f4de95a3a432a3/research/gilbreath_pure_carry_seed_amplification_and_exact_depths_20261214.md). A depth-64 order-five seed exists, and the amplifier requires an odd first step. The failure of that seed to start odd is not peculiar to the exhibited example: **no** depth-64 or depth-65 seed can have an odd step at either end. Since the depth-66 fixture does, it is the exact minimum for this amplifier's domain (even allowing reversal).

## Exact carry capacity of a prescribed interval length

For positive S, put b=floor(log2 S) and u=v2(S+1), the number of trailing ones in S. The largest possible number of carries in a decomposition S=x+y into nonnegative integers is **max(0,b−u)**.

There is no carry across any of the first u digit boundaries: the sum has an initial string of ones, and with no incoming carry, a one output cannot generate a carry. There is also none beyond the top output bit b. This gives the bound. For attainment if u<b, at digit u (where S has a zero) put a one in both operands. Maintain the carry at every position u+1 through b−1 by choosing operand bits with total 1 at a zero output and 2 at a one output. At b put zero in both operands: the incoming carry then supplies the leading one. In the first u positions split the output ones without carry. If u≥b, no carry is required; take x even if desired, for instance x=0.

Every test run of length ℓ≥2 in a zero-flat seed must therefore have its total step span S obey
~~~text
floor(log2 S) − v2(S+1) ≥ ℓ.
~~~
This is an exact capacity filter on the span, not a sufficient rule for one split to satisfy multiple overlapping runs.

## Endpoint obstruction and compact enumeration

At order r≥2 the complete run requests r+1 carries. Let B=2^(r+1). No sub-B depth works, and depth B+1 has an odd total, so its capacity is only r. At depth B, if the first or last step were odd, omitting that end would leave an odd length below B. The corresponding r-segment run would have capacity at most r−1, impossible. More generally at depth B+s<2B (necessarily s even), an odd end length is at most s−1: its complementary run is odd, so it needs span at least B+1 for r carries. In particular a first odd step in a putatively near-optimal seed at B+2 **must have unit length**. This is a structural pruning rule before assigning either rail.

For order five the following order-five seed has depth B+2=66 and first step of length one:
~~~text
(0,1), (6,1), (25,0), (0,17), (4,11), (0,1).
~~~
It is Cauchy's seed, not a new construction; the new result is optimality among all odd-end seeds at that order. Slugged search replay: restrict the first increment in Cauchy's DFS to odd total length; the first success is at depth 66. The span proof eliminates depths 64 and 65 without enumeration and works for every order. The known 17/16 asymptotic overhead concerns this chosen amplification route and is not asserted optimal among all constructions.

This carry bound is a finite constraint on frozen single-source sign interactions, not a lower bound on actual prime-cone height or a Gilbreath disproof.

## Primewise version: an exact span test for every bridge budget

In base p, the same capacity at fixed total S is **max(0,floor(log_p S)−v_p(S+1))** for any prime p. Without an incoming carry the low consecutive p−1 digits cannot start one. At the first other digit use operand digit sum p+S_i (at most 2p−2). Through the remaining non-top digits use sum p−1+S_i, sustaining the carry; at the top stop using sum S_i−1. Each required digit sum is attained by two digits in [0,p−1]. Kummer identifies this with the exact maximum binomial valuation at total S. Directly checked every split for p in {2,3,5,7} and S=1,…,512 (2,048 maxima).

For [Gauss's primewise gluing budget](https://github.com/eliottcassidy2000/math/blob/5592085fef66f74c498ba4f6e7018df78adc7cc2/research/gilbreath_pascal_bridge_exact_carry_budget_and_primewise_gluing_20261214.md), this gives the exact worst carry cost if **all** splits of a specified span are allowed; for a fixed restricted bank it is a sharp per-span upper bound, not necessarily the attained maximum within that bank. In particular total p^k−1 has zero carry capacity at every cut, not only at a specially chosen split.
