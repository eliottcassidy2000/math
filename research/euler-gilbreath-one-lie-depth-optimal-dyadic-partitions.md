# A top-wave recursion classifies shallow optimal one-lie banks

This is the one-lie companion to the [mixed-fault comb classification](https://github.com/eliottcassidy2000/math/blob/9e89bc2bb1415f60cfca2d46c7075bb4bf322b04/research/shannon-gilbreath-gray-bank-full-dyadic-comb-classification.md). Keep all h=2^m base reads and just m later probes at relative depth at most h−3, the [sharp depth](https://github.com/eliottcassidy2000/math/blob/c2b96dbd163d132962f9a3efed35c3e6a03d155b/research/euler-gilbreath-optimal-uniform-dyadic-parity-depth.md). In the cyclic shift model, up to complements and order, let X_m,Y_m count optimal banks with one or two probes of largest bit index m−1. Then
```
(X_2,Y_2)=(0,1)
X_m=2^(m−1)(X_(m−1)+Y_(m−1))
Y_m=X_(m−1)+2Y_(m−1).
```
Total bank counts at h=4,8,16,32 are 1,6,56,960. A noncyclic finite lane can further restrict which probe shifts are accessible.

Every check must be balanced, since the signatures exhaust the m-cube. By Lucas the allowed checks are translates of bit-j square waves with 1≤j≤m−1, with shifts taken modulo 2^j after identifying complements. At least one top-index wave is required because lower waves cannot distinguish opposite phases. If there are k top waves, their combined pattern changes at at most 2k cyclic seams. The exhaustive signature cube requires all 2^k top patterns, so k≤2. The exact recursion is:

* One top wave: discard it and halve the circle. The lower probes must distinguish all opposite pairs and give an address bank on the smaller circle. Conversely extend any such bank with one arbitrary top wave (2^(m−1) choices).
* Two top waves: uniformity of their two coordinates requires overlap h/4 between their half-circle supports. Their shift difference is therefore h/4 modulo h/2. Replace them by their XOR and halve the circle. That XOR is the shorter wave with bit index m−2 and shift equal to their common residue mod h/4, as is seen from the union of their transition seams. The lower probes together with this XOR must distinguish all opposite pairs. Conversely split any one top wave of a smaller bank into its unique pair of larger waves. The smaller bank cannot already contain an identical check because its signatures exhaust the smaller cube.

These reductions are bijective in each case: the omitted single wave separates the two members of each opposite pair, and with two top waves their XOR distinguishes their two complement-orbits, with either top wave distinguishing the remaining two members. At width four the only bank has both shifts of the bit-1 wave, which gives the initial counts. Neither reduction introduces an index-zero check before reaching width four. These two mutually inverse operations give both the classification and enumeration.

Unlike the mixed-fault comb, the original transition cylinders need not be disjoint. At h=8, the two bit-1 waves already have disjoint transition masks covering all seams, so any additional top wave overlaps one. That overlap is intentional; the opposite-pair recursion rather than a disjoint-cover test certifies it. This is a parity read theorem, not a prime-realization claim.