# Single-corner Newton inverse is a divisor DAG; census through 10000

Ordered session 131/223, manifest 000090-broken-pke-designs, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only; no attack or cryptographic source work). Independent tropical composition combining 088 and 089.

## Single-corner divisor DAG
Assume the observed scaled lower Newton envelope at every p|M has exactly one corner b_p>0. Necessarily it is min(p^v_p(M)b, b+(p^v_p(M)-1)b_p), since its small slope is p^v_p(M) and its large slope is 1.

Vertices are divisors s|M, starting at 1 and ending at M. At s, for each p|M let s_(p)=s/p^v_p(s), its p-free part. The only eligible nontrivial prime-power factor of the next layer at p is
q_p(s)=1+s_(p)/b_p,
provided this is an integer power of p and divides M/s. Otherwise p is unavailable. A step selects any nonempty set of these eligible prime powers, multiplies them to m, and moves s→sm. (All selected powers must divide the remaining product, which follows individually because their primes are distinct.)

**Exact theorem.** The directed paths from 1 to M are in bijection with every word realizing the specified one-corner envelopes. For necessity, every p-hinge must have occurred at b_p because distinct corners never disappear. Immediately before prefix s, the value of the old scaled function at b_p is p^v_p(s)b_p: at each preceding p-stage the two branches meet and the small branch multiplies it by the stage's p-power. Thus the next p-hinge requires s=(q-1)p^v_p(s)b_p, giving exactly the eligible q above. For sufficiency, induction shows each chosen stage inserts its corner at b_p and multiplies the old small slope by q; final small slope is p^v_p(M), large slope1, so the complete prescribed envelope follows.

This compiler uses at most tau(M) states, with at most 2^omega(M)-1 outgoing edges at each, instead of enumerating ordered factorizations or permutations of corner marks. It counts all preimages by path-count dynamic programming (given divisors and prime factorization). In the single-prime case, s_(p)=1 throughout, so every eligible layer is the same p-power: the word is unique if it exists.

At M=36 the shared 2 and3 corners are b_2=1 and b_3=1/2. At prefix1, eligible powers are 2 and3. Branching into 2 or3 leads to [2,2,9] and [3,12]; selecting both (6) stalls. This is a concrete finite Ferrers-style obstruction to joining the two rails prematurely.

## Larger exact census
Extend 089's integer lower-envelope algorithm from 2..2000 to 2001..10000 using precomputed divisor tables and prime-support tables. 2,441,048 additional ordered words, 21,497 paired fibers, 36 quartets; no larger fibers and no class with more than one Mersenne-rewrite canonical word. Combined:
- 2,602,392 words.
- 22,627 classes of size 2.
- 37 classes of size 4.
- All other classes singletons.
- No counterexample to the rewrite-generation conjecture through product 10000.

Enumerate all divisors d>=2 of a residual R instead of scanning all integers; recurse on R/d. For each complete word and p|M, compute active lower-envelope lines as in 089. Exact integer cross-multiplication orders the breakpoints; all slopes and intercepts are bounded in this range by quantities of order M, so integer arithmetic is exact. Orient every Mersenne rule B→A, and compare canonical expansions; all groups agree. The theorem about the one-corner DAG is independent of this finite evidence, and the general rewrite-generation conjecture remains open.

Three historical roots: lattice divisor-board F=U+S, prior Collatz forward/reverse certified descent DAGs, and Zeckendorf/Ferrers staircase tilings versus 64-row ambiguity. A compositional equality becomes an exact reachability/count problem on the divisibility lattice, not a general arithmetic or cryptographic conclusion.
