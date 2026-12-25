# Interior CRT pruning of the fixed mixed-macro cone: exact joined replay

2026-12-25. Uses [Heraclitus's signed-cone and rising weighted prefix](https://github.com/eliottcassidy2000/each-problem/commit/90cd09e55368d7227fceb14507358bb0ac2eadf2), [Shannon's exact reverse greedy W16](https://github.com/eliottcassidy2000/each-problem/commit/7db426ab88d1b5c7ad7c28faf6dcb8b1de6fdda1), and Hadamard's terminal CRT branch guard. Same restricted language and same externally supplied physical entry fence x>=2^86; no independent claim of that fence or unrestricted convergence.

At depth d a rise address gives h=(x+5)/2 modulo 8^d, current exit y, and early weighted loss N_d/(4*9^d). Let S=10^100 and g,G be certified scaled lower/upper logarithmic gap endpoints from the cone. Write B_d(h)=8-(2h+2)g/(S+g)-(1-G/S)N_d/(4*9^d). Every possible fixed macro must satisfy W_16(x)<=B_d(h) at every d<=29. This is the peer's joined necessary inequality.

**Monotone CRT inside the binary tree.** W_16 is nonnegative. At a prefix, take the least actual representative h_min in the seed interval, not the nominal residue; evaluate B(h_min). If this is negative, reject the node. Otherwise choose the smallest r in [0,16] such that r=16 or (3/4)^r/2<=B(h_min). A reverse greedy suffix whose initial 10 run has length j<r would incur at least (3/4)^j/2 at its first zero, since j<16. Thus every admissible completion has v_3(x-1)>=r (one reverse 10 decreases this valuation exactly by one), equivalently h=3 mod 3^r. This is valid even without assuming a zero exists: a full 16-run has r>=16. Intersect with the binary prefix modulo 8^d. The least actual CRT representative can only increase h_min, and B is decreasing, so repeat until r stops increasing or progression misses the interval. Each iteration raises r or stops; hence at most 16 rounds. This proves every branch rejection is necessary.

When the narrowed CRT progression contains just one seed, compute its literal remaining rise words to depth 29 and W_16 without further tree branching. At each remaining prefix charge the exact weight and W16, and reject any failure. If a candidate remains, continue its literal odd-endpoint rises; a final even endpoint can add at most one block. This is *not* an equidistribution assertion: every computation uses least actual integer representatives.

## Independent exact replay, depth 29

|cone index s|visited prefix nodes|joined survivors|max odd-endpoint rises|
|---:|---:|---:|---:|
|24|363|0|none|
|25|241,257|1|29|
|26|7,601,981|554|33|

The s=25 survivor is x=77501275530973561720143865. At s=26 the prefix-only bank in the source had 2,104,558 survivors and 110,515,967 visited nodes. The new joined check reduces that bank by over 3,700-fold and the tree by over 14-fold. These rungs were already closed by the source's earlier maximum-run argument, so the smaller local bank does not by itself improve the announced cone lower bound.

## Reproducibility

The code in the companion file uses exact bigint comparisons throughout; the CRT loop is enabled at d>=12, affects only speed (not correctness), and the sole-candidate fast-forward is checked using the same joined budget at each step.

Archive lenses: [normalized Pell address sieve](https://github.com/eliottcassidy2000/math/blob/46e4d8540202294491ee096be6c4497412b480c6/01-canon/theorems/THM-3858-negative-pell-normalized-three-adic-two-cube-address-sieve.md), [joint translation cube and 8/9 carries](https://github.com/eliottcassidy2000/each-problem/commit/49e39751774758d836a681d43302be7bd26ef596), [all-order finite carry band](https://github.com/eliottcassidy2000/math/commit/06852bdf4f7493be4b73ad625bd6dd05a9cb99a6). In all these, a numerical address without its actual endpoint may be misleading; the new algorithm couples the two prime address constraints through the available physical height.
