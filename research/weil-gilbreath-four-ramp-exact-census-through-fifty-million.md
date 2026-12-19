# Exact four-ramp census on primes through 50,000,000

The [range-plus-one classification](https://github.com/eliottcassidy2000/math/blob/22792189c65822311b745a219bc183319f1eb03f/research/littlewood-gilbreath-range-plus-one-depth-four-ramp.md) identifies the translated four-periodic ramp as producing a constant depth-four row of height two, and gives a seven-gap witness below ten million. I scanned the consecutive odd primes through 50,000,000, allowing each cyclic phase of the increasing and decreasing ramps. The maximum is still seven half-gaps, with **exactly seven** starts attaining it:

    start       end          first four half-gaps
    73547       73607        3,4,5,6
    374753      374819       4,5,6,3
    1111007     1111067      3,4,5,6
    3646481     3646583      6,7,8,9
    9308567     9308627      3,4,5,6
    42378451    42378517     6,5,4,3
    45714919    45715027     9,8,7,6

There are exactly two new ties beyond the old cutoff, both decreasing ramps. Each of the seven produces three consecutive 2s at depth four; any contiguous length-eight ramp would have produced four. This is only a census of the specified ramp, not an upper bound on every positive divisible plateau, nor an asymptotic limit on its prime realizations.

Two independent checks: one passes through 3,001,133 odd primes from Eratosthenes, updating eight finite states for rotations of the difference cycles (1,1,1,−3) and (−1,−1,−1,3). The second restarts at each prime: read its next four half-gaps a, put m=min(a), and check a_j−m equals (a_0−m+s j) mod 4 for s=1 or 3, j=0,1,2,3. If either passes, continue as long as the actual half-gap equals a_(j mod 4); record maximal windows through the same cutoff. Words of length less than four cannot affect the reported maximum.
