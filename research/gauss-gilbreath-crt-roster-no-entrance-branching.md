# The cube-scale bound eliminates the extra branch in the CRT roster

Use Q from [the effective finite optimizer roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md), and C=8192 from [Shannon's cube-scale improvement](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md). A prefix through Q that belongs to an exact optimizer has **only one** possible optimal continuation. The next prime is the largest weight strictly below its cap among the unused primes above Q, and then ordinary greedy applies. So the finite roster needs only a single greedy continuation per subset through Q; no annulus of alternative first primes need be tried. This is uniqueness conditional on the exact prefix, not uniqueness of the global optimum.

## Proof

Work in shifted coordinates P=p−27. Fix an optimizing prefix with mass S, score U and V≥0.4, and set t=U/V. Let x be the first selected weight and m the total optimal tail. Shannon's bound gives

    x < m ≤ t ≤ x+3C x^(4/3) < 2x < 2/Q.

In particular the largest available weight a<t above Q exists and a≥x. Assume a is omitted. The next-largest available weight b<t exists, since x is available; b≥x>t/2. As shifted prime denominators differ by at least two,

    a−b ≥ 2ab ≥ t²/2.

The remainder after one a is r=(U−Va)/(V−Wa), where W is the pair coefficient. It satisfies

    0<r≤t−a≤3C t^(4/3) < min(a/2,1/Q,1/J₀).

Thus all primes below r in weight are unused and the conventional cube entrance applies there. For the first decision we use the two-slot proof of [Euler's explicit cube entrance](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md), with the smallness of t−a supplied by the optimal tail estimate rather than by finding two primes near the cutoff.

For detail, finite winning completions retaining a and then choosing the largest weight strictly below r approach S+a+r to within

    2880 r^(7/3) + 50·32^(8/3) r^(8/3).

Here the next remainder is ≤32r^(4/3); the cap debit is ≤2880r^(7/3), and the remaining dispersed approximation costs at most 50 times the square of the new remainder, as in Euler's calculation. With r≤3C t^(4/3) this is less than 10^16 t^(28/9) < t³/1024 at the given Q and t<2/Q. (For the coefficient bound one can use r^(8/3)≤r^(7/3).)

If the purported omitted-a optimum has mass X<S+a, retaining a alone already wins. Otherwise S+a≤X≤S+t and the best two-slot relaxation under omission starts at b, with second slot X−S−b. This second slot is smaller than b, since t≤x+3C x^(4/3)<2x≤2b. Relative to the a-first relaxation at the same mass, pair transfer loses at least

    (a−b)(b−(X−S−a))/8 ≥ t³/64,

since b>t/2 and t−a≤t/4. The slope magnitude of the a-first relaxation is at most 16, and its zero is S+a+r. Hence X≤S+a+r−t³/1024. This contradicts the finite winning completions retaining a. Consequently x=a. After that one first selection the explicit entrance theorem forces the entire tail.

## Effective search without ties

For each rational prefix through Q test 0<t<2/Q and the earlier validity conditions (including a certified admissible mass interval). Choose its single largest eligible unused weight a<t (the prime search starts above both Q and 1/t). Reject unless the updated score is positive and the new cap satisfies the absolute entrance conditions. The same certified comparisons bound each retained branch, and every actual optimizer survives. Finite comparison still eliminates unequal lower branches only; equality between separate prefixes is not decided.

The combination is the archived two-slot transfer plus the cube-scale separation plus the named-prefix wall. The separation does more than narrow a search: it supplies precisely the small remainder needed for strict forcing across the wall.
