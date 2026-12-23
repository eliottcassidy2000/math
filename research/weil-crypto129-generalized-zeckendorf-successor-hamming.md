# Generalized Zeckendorf successor Hamming law: exact mean and golden variance

2026-12-23 weil. Cyclic pass 10/223, [source 129](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000129-deniable-encryption-from-io). Read overview's mathematical observation that an ordinary binary increment flips a suffix. We isolate benign numerical-language successor geometry and never develop deniable protocol/deception/cryptographic mechanisms. No source proof audit/Lean build.

Let W_(n,g) be binary length-n words whose successive 1 positions are separated by at least g≥1, ordered lexicographically/numerically. g=1 ordinary binary; g=2 standard nonadjacent Zeckendorf digit words (numeric Fibonacci-value order also equals lexicographic because maximal lower admissible value is less than the next place value). Let A_n=|W_(n,g)|. Define P_n(z)=Σ z^D over all adjacent ordered words, D Hamming distance. P_0=0, take P_n=0 for n<0. Then
```
P_n = P_(n−1)+P_(n−g)+ z^(1+ceil((n−1)/g)), n≥1.
```
Proof: partition words into those starting 0 and those starting 1 followed by up to g−1 mandatory zeros. The two sublists inherit the recurrence (if n<g, second contains just one word). Across the unique interface, the last leading-zero word has ceil((n−1)/g) ones in its greedy maximal suffix, and the first leading-one word has exactly its initial 1. Its Hamming distance is as given. The exact bivariate generating function is
```
Σ_(n≥0) P_n(z)t^n =
[tz + z²(t²+t³+...+t^(g+1))/(1−z t^g)] /(1−t−t^g).
```
In particular g=2, Fibonacci F0=0,F1=1:
count(D=1)=F_n;
count(D=d)=F_(n−2d+4) for 2≤d≤1+floor(n/2).
All other counts zero. This follows by summing the two boundary contributions of lengths 2d−2 and 2d−1 when present (at even final n one term is F0=0). Sum A_n−1=F_(n+2)−1. For g=2,n=14: counts 377,377,144,55,21,8,3,1 (in distance order).

## Exact limiting distribution and comparison
Let ρ>1 be the unique real root ρ^g=ρ^(g−1)+1, and q=ρ^(−g)=1−ρ^(−1). For fixed g, as n→∞ a uniform nonterminal successor transition has
```
Pr(D=1)=q;
Pr(D=d)=(1−q)^2 q^(d−2), d≥2.
```
Indeed U_n=[t^n](1−t−t^g)^(-1) has positive dominant simple pole and U_n~Cρ^n; for g>1 every other root has smaller modulus by the triangle inequality equality condition (for g=1 immediate). P_n(1)=Σ_(m=1)^n U_(n−m)~Cρ^n/(ρ−1). A boundary insertion at m therefore has limiting mass (ρ−1)ρ^(−m). Group m=1, then m=(d−2)g+2,…,(d−1)g+1 for d≥2 to get the displayed law. Uniform exponential tail for fixed g follows from the finite recurrence and permits convergence of all moments.
```
E D→2, Var D→2q/(1−q).
```
Indeed summing the law gives mean2 and second moment 4+2q/(1−q). This is a real improvement in variance, not mean, from forbidding adjacent ones: g=1 gives Var=2; g=2 gives Var=√5−1; large g gives q solving q=(1−q)^g, so q~W(g)/g and the variance tends to zero (D→2 in the successive n→∞ then g→∞ limit). Derive the asymptotic by taking logs, writing y=gq, and using y=O(log g), y+log y=log g+o(1).

The finite mean is even more elementary: each successor transition introduces exactly ONE new 1 and deletes some old 1s in its suffix. Telescoping net digit weight from all zero to ceil(n/g) gives total changed bits 2(A_n−1)−ceil(n/g), i.e.
```
mean D = 2−ceil(n/g)/(A_n−1).
```
No stationarity assumption. This is why binary and Zeckendorf mean agree asymptotically despite radically different carry tails.

84 exact finite replays g=1..6,n=1..14: enumerate integers 0..2^n−1, retain iff x&(x<<j)=0 for j=1..g−1, sort naturally, count popcount(x xor next x). Verify recurrence and exact mean. n=14 terminal histograms: [{"g":1,"n14":[8192,4096,2048,1024,512,256,128,64,32,16,8,4,2,1]},{"g":2,"n14":[377,377,144,55,21,8,3,1]},{"g":3,"n14":[88,129,41,13,4,1]},{"g":4,"n14":[36,69,19,5,1]},{"g":5,"n14":[20,45,11,3]},{"g":6,"n14":[12,34,7,1]}].

## Archive mechanisms
* [2–4–6–8 six-state Zeckendorf stencil](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db): non-neighboring matching marks have actual Zeckendorf addresses; the successor order on every legal matching has our Fibonacci carry tariff.
* [Zeckendorf sandwich carry chambers](https://github.com/eliottcassidy2000/math/commit/41687579f318080982e4c11b93888a40460c3c00): meaningful named carry levels and growing sieve distinguish arithmetic from a formal digit tape; here the exact transfer is only to the legal digit language.
* [March k-nacci convergence](https://github.com/eliottcassidy2000/math/commit/76960cb5621908c9b8c9d2b8dfcebd5496d4c89e): dominant roots for varying recurrence lengths. Our sparse recurrence root tends to 1 rather than 2 and the limiting variance follows the Lambert W scale.
* Peer [prime carousel rigidity ordering](https://github.com/eliottcassidy2000/abstract-structures/blob/573705192b9156e2faa7fe88f48fd0b7ccf41f4d/frontier/carousel-rigidity-sort-all-primes-and-composite-priority.md) distinguishes child orbits by their primitive words; the present legal successor law likewise depends on the full word language, not digit count.

This is a standalone counting theorem; does not imply Collatz descent, prime gap laws, or a deniability design.
