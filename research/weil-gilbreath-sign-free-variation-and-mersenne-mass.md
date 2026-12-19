# Sign-free Gilbreath run budgets: variation and Mersenne mass

Let g be a tape of positive integer half-gaps, D its unsigned adjacent-difference operator, and q≥2. This removes all comparison-sign restrictions from the [strictly coherent bound](./weil-gilbreath-strict-coherent-positive-run-sharp-height.md), at the price of controlling variation and mass, not just range. It applies to consecutive-prime half-gaps but the extremal tapes below are synthetic.

## Sharp sign-free variation at depth three

If an L-cell block in D³g consists of positive multiples of q, write n=L+2 and b= Dg on its input interval, so b has length n. The reverse triangle inequality gives

    (D³g)_i = ||b_(i+2)−b_(i+1)|−|b_(i+1)−b_i|| ≤ |b_(i+2)−b_i|.

In each of the two parity subsequences of b, every adjacent pair therefore has sum at least q. Pair disjointly in each subsequence. The top tape consequently has variation at least

    q [ floor(ceil(n/2)/2) + floor(floor(n/2)/2) ].

The periodic tape (1,1,1,1+q) repeated has Dg=(0,0,q,q) repeated, D²g=(0,q,0,q) repeated, and D³g=q everywhere. Starting at the first 1 attains the displayed variation for every L. The range stays q indefinitely: no sign-free bound on run length can depend only on the range for arbitrary tapes. More generally if g has at most k weakly monotone pieces and range B, its variation is at most kB, so this estimate forces enough pieces (or enough range) in that run's support.

## Sharp mass at all Mersenne depths, and a strict gap elsewhere

At depth r≥1 put m=r+1. If L consecutive cells are all ≥q, examine their input tape x_i=g_i−1 of length L+m−1. Every m-window with output ≥q contains an x_i≥q, since unsigned differencing cannot increase the range on the first step or increase the subsequent maximum. Pairwise disjoint windows therefore give

    sum x_i ≥ q floor((L+m−1)/m).

If m is a power of two, this is sharp for every L, even with the stronger requirement that every output be exactly q: put one q every m cells starting at index m−1, all other excesses zero. On binary values 0,q, absolute difference is exactly XOR after division by q. Every coefficient of the r-th Pascal row is odd for r=m−1, so exactly one pulse in each window gives q. This uses the [actual prime parity-shadow transform](./weil-gilbreath-actual-parity-random-mark-series-unconditional.md) as an algebraic dictionary, not as prime realization. In particular at depth three the same periodic tape gives both sharp variation and sharp mass simultaneously.

If m is not a power of two, call a window light if its excess mass is exactly q. It must consist of one pulse q and zeros; its offset must be odd in the r-th Pascal row. Consecutive light windows carry the same pulse backward through offsets, wrapping when it exits (the next entering entry must then equal q). Thus a light streak is at most K=2^(1+v_2(m)): binary submasks of r form blocks of 2^v_2(m) consecutive offsets, and only the first and last blocks join around the circle. At least floor(L/(K+1)) windows are heavier, contributing at least one extra unit each. Since each input cell occurs in at most m windows,

    sum x_i ≥ ceil( [q L + floor(L/(K+1))] / m ).

Take the larger of the two mass bounds. The second gives a strict asymptotic density gap beyond q/m at non-Mersenne depth; no optimality claim there.

A simple actual-prime refinement uses the wheel at 3: for primes >3 there are no adjacent half-gaps both equal to one, since then three consecutive primes would occupy all residues mod 3. Hence each m-window has at least floor(m/2) positive excess entries. If its output is ≥q, its excess mass is ≥q+floor(m/2)−1. This rules out the sharp pulse tape as a long actual-prime witness, but does not exclude long runs.

## Actual-prime check, with signs unrestricted

Sieve odd primes from 5 through 15,485,863; form successive half-gaps, take three unsigned folds, and scan strictly positive multiples (literal zeros reset). For q=3,5,7,11,13 the longest runs in this prefix are 10,7,6,5,5. First witnesses start at 4,262,611; 4,816,673; 10,870,471; 8,677,829; 14,026,801 respectively. Their true top variations are 88,105,50,88,74 against lower bounds 18,20,28,33,39. The previous strict comparison-sign runs were 1,2,1,1,1 on the same prefix. These are finite data, not uniform upper bounds for actual primes.
