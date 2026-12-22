# Periodic automatic Collatz sources through six states, and a sharp all-state tail-height bound

2026-12-22. This is a distinct fast-period algorithm extending [Riemann's three-state theorem](https://github.com/eliottcassidy2000/math/blob/aa50a826a3c660df3de346d0c21e886b2aff4c8a/research/riemann-qpoly-complete-three-state-positive-source-classification.md) and independently matching the periodic half of [Shannon's complete four-state theorem](https://github.com/eliottcassidy2000/math/blob/bc6d3f61f37ddda9ae10e39e7fc5f7be16574aa8/research/shannon-collatz-complete-four-state-automatic-positive-source-two-place-forest.md). We do not exclude nonperiodic sources at five or six states. Here T is the shortcut map (3x+1)/2 if odd, x/2 if even; the DFAO reads binary addresses MSB-first, normalizing leading zeros by an initial zero self-loop.

## 1. Period bound improves from exponential to linear in dyadic exponent

Let an m-state DFAO have eventually periodic output tape of least eventual period r=2^e d with d odd. The odd part bound d≤m follows from d distinct late prefix addresses and arbitrarily long equal-state suffix blocks, as in the prior proof.

A sharper general bound is **e≤m−1**. For states a,b define the equivalence relation E_k by equality of their output for every suffix word of length at least k. E_0 is ordinary behavioral equivalence. The relations are nested, and (a,b) belongs to E_(k+1) iff (δ(a,i),δ(b,i)) belongs to E_k for i=0,1. If E_k=E_(k+1), they all stabilize. Every strict step merges equivalence classes, so stabilization occurs by m−1. For a fixed odd d, consider states reached by arbitrarily large canonical prefix addresses having the same residue mod d. If 2^e d is an eventual period, these state pairs belong to E_e: append any suffix of length≥e to sufficiently large representatives. Hence they belong to E_(m−1), which yields a period 2^(m−1)d and, more precisely, the minimal dyadic exponent at that odd d is at most m−1. No comparison of all 2^m kernel outputs is required.

## 2. Exact persistent-pair algorithm, no large period product graph

For each odd d≤m build the product automaton of m states and d residues. Start after actual leading digit1. Keep reachable states; delete zero-indegree vertices repeatedly. Remaining state sets S_r at residue r are precisely those occurring at arbitrarily large prefix addresses. Record the maximal canonical word length D of the transient states.

For each residue, put every unordered distinct pair from S_r into a common pair carrier. The carrier is closed under the two transitions, with equal-state images discarded (they remain equal forever). It has at most binom(m,2) states. Delete zero-indegree pairs again, recording longest incoming transient path length. For an output labeling:
* If any persistent pair has unequal output bits, arbitrarily long suffix disagreement occurs; no eventual period with this odd part.
* Otherwise e=0 if no bad pair, or one plus the longest incoming path to any bad transient pair. This is EXACT, since every pair in the carrier can occur among arbitrarily late prefixes of one residue class, and every word of length e acts on that pair. The equivalence proof above gives e≤m−1.

The criterion needs only the small md product and the one pair graph per transition table and odd d, shared by all 2^m output masks. Construct the period table by appending each length-e suffix to a representative of S_r. All addresses n≥2^(D+e) have the correct eventual output. Compare the finite prefix, take the exact last deviation plus one as tail start, then invert the literal affine carry of the periodic word and its preceding prefix over the rationals (odd denominators). This recovers the unique 2-adic source of that DFAO. Every reported positive integer example was additionally iterated for 256 shortcut steps against its actual tape.

Canonical accessible transition tables are obtained by numbering states in order of first encounter in the transition list: each new slot may introduce only the next unused state, cannot process a state before discovery, and must eventually discover all m. This is one label per accessible rooted transition table up to state relabeling, **not minimization by behavior**. All sources admitted by ≤m states appear either at smaller m or in these tables; in this census the source sets are nested. The three-state labeled count independently replays Riemann's 1,372 periodic tables and 30 distinct sources; the four-state labeled count is 145,816 of 262,144 tables.

## 3. Exact enumeration through m=6

| accessible canonical states | transition tables | transition+output tables | periodic-tail tables | distinct rational 2-adic sources | positive integer sources |
|---:|---:|---:|---:|---:|---:|
|2|4|16|12|6|2|
|3|45|360|146|30|4|
|4|816|13056|2564|200|9|
|5|20225|647200|61004|1950|29|
|6|632700|40492800|1858140|25178|88|

The count of positive sources for periodic tails through m states is **2,4,9,29,88** at m=2,...,6. (For m=1 no positive source.) All positive sources in these finite lists reach 1; only m≤4 additionally has the independently established nonperiodic exclusion. At six states the maximum eventual period is 32; the maximum least tail start is 16 and the maximal safe prefix bound in our chart is 32. At five states these three are 16,8,16; at four 8,4,8. At six states the period histogram on canonical tables is 1:1764598, 2:38122, 3:3690, 4:18692, 5:240, 6:2798, 8:14128, 10:160, 12:2624, 16:8928, 24:1088, 32:3072.

Five-state positive sources:
    1,2,3,4,5,6,8,10,12,13,16,17,20,21,24,26,32,40,42,52,53,64,80,85,128,160,170,256,512.

Six-state positive sources (88):
    1,2,3,4,5,6,7,8,10,11,12,13,14,16,17,20,21,22,23,24,26,32,34,35,40,42,44,45,48,52,53,64,68,69,70,80,84,85,96,104,106,113,128,136,151,160,168,170,181,208,212,213,227,256,282,320,340,341,426,454,512,544,640,672,682,848,852,853,1024,1280,1344,1364,1365,1706,2048,2560,2688,2730,3413,4096,5120,8192,10240,14563,21845,43690,65536,131072.

## 4. Sharp height bound for every m, on the alternating-tail class

For a tape eventually alternating with least eventual period 2, if it is not globally alternating then initial state cannot occur after ANY positive canonical address. Otherwise append arbitrarily many zeros (initial zero loop), then an arbitrary suffix; at arbitrarily large addresses this forces every output from initial state to equal the tail's appropriate last-bit phase, including zero. Contradiction.

At least two distinct positively reachable states are persistent (even and odd tail outputs differ). For the last bad positive index n, of bit length L, every proper nonempty prefix along its canonical word must be transient. Indeed if that prefix were persistent, appending the same nonempty suffix would reproduce the last bad output at arbitrarily large addresses of the same parity. No such transient state may repeat along this path, since a repetition gives a reachable cycle. At most m−3 transient positive-reachable states exist (initial excluded, at least two persistent). Thus L−1≤m−3, so n<2^(m−2), and the least tail start N≤2^(m−2). If only index0 is bad then N=1 still satisfies the bound. For m=2 the nontrivial eventual-alternating case is impossible.

The actual positive orbit at N must be 1 or 2, the only fixed solution of its alternating two-step affine carry. Reversing any step of a positive orbit multiplies height by at most two. Therefore for m≥3
    x_0 ≤ 2^(2^(m−2)+1)
whenever its parity tape is eventually alternating and has a normalized m-state DFAO. This is SHARP: choose x=2^K with K=2^(m−2)+1. Its parity is zero at n<K then agrees with the final binary digit. Use the initial leading-zero state, a chain of m−3 states to read the short positive binary words, and two final-digit states. On the first m−2 positive canonical digits send to the even final state regardless of that last digit, then read remaining digits normally. Short positive words emit zero; all n≥2^(m−2) emit their final digit, giving exactly the desired sequence. Hence the extremal values 8,32,512,131072 at m=3,4,5,6 arise from a single sharp theorem. This sharp height bound is specifically on the eventual-alternating class, not a global bound on arbitrary positive divergent sources.

## Three source-pinned historical mechanisms

* [Tournament hypercube road-coloring/synchronization](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/04-computation/conn_crossing-roadcoloring_kps-Sx-wf.py) distinguishes true state synchronization from a permutation toggle. The stronger periodic algorithm uses **output** equivalence of pairs rather than demanding exact state equality.
* [October algorithmic Collatz atomic source measure](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/algorithmic_collatz_measure_20261005.md) retains every named integer independently of Haar mass. Here rational seed inversion after the finite parity prefix recovers exactly that physical atom.
* [Gilbreath linear binary-tail reserve](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/gilbreath-linear-binary-reserve-sharp-dyadic-and-cap-three.md) maintains the actual dyadic prefix horizon rather than replacing it by independent local probes. Here the last bad canonical prefix and the persistent pair constraints give the exact all-state alternating-tail horizon.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/a5ed31dc75cd9e40f00a18a7ac24191e92d1f7c8/research/code/hadamard_collatz_periodic_dfao_pairgraph_2to6.js), with 7,342 independent original product-graph cross-checks at six states plus 256 physical parity checks per positive example. All arithmetic seed operations are exact BigInt.
