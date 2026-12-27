# Two independent two-run ports in the seven-Mersenne founder
2026-12-27. Exact bilinear universal module operator, secondary 21 founder, and divisibility-seven criterion. Extends the known one-port seven-Mersenne construction without asserting general Chan–Pak.

## Named ports
Use outgoing masks (zero-based) [678,160,1018,1011,995,960,899,768,515,2]. This is the strong ten-site founder. Its site 9 has the sole outside exit 1; sites 3 and 4 form a transitive module whose sole outside predecessor is site 2. These two ports have disjoint boundary witnesses and are disjoint modules. Replace {3,4} by any nonempty tournament A and {9} by any nonempty tournament B, keeping the same external contacts. The quotient is strong because the founder is strong; replacing any quotient vertex by a nonempty tournament maintains strong connectivity (external directed cycles through the vertex connect even internally unrelated sites). Every Hamilton path visits A in at most two contiguous runs: each noninitial run enters from the same site 2. Every Hamilton path visits B in at most two runs: each nonterminal run exits to site 1.

For any nonempty tournament U set h_U=H(U) and f_U=Σ_{S⊆U} H(U[S])H(U\S), with H(empty)=1. Set g_U=f_U−2h_U. Fix an exterior skeleton of a Hamilton path, naming the number of nonempty A and B runs. Each one-run placement has h internal choices; each two-run placement has g choices (ordered nonempty partition, independently a directed Hamilton path in each part). External contacts are constant, so the internal choices are independent. Consequently the output count is a universal bilinear form in (h_A,g_A) and (h_B,g_B). This uses two literal caps, not merely four-point interpolation of an unknown function.

The four coefficients are fixed by inflating each port to a transitive block of size 1 or 2, whose (h,g) are (1,0),(1,2). Subset Hamilton DP gives the table with rows |A|, columns |B|:
1,1=253; 1,2=509; 2,1=441; 2,2=889.
Therefore the skeleton coefficient matrix (row A runs, column B runs) is
[[253,128],[94,48]].
Equivalently the universal law is
**H(out)=48 f_A f_B −2 f_A h_B +32 h_A f_B +h_A h_B.**
In the (f,h) coordinates its integer matrix is [[48,−2],[32,1]], determinant 112=16·7, Smith factors 1,112. For verification the transitive 3×3 table is rows (253,509,1021),(441,889,1785),(817,1649,3313). All nine boards and all 36 pairs from six modules were replayed by exact DP, including the two types of triple, a strong four-tournament and a regular five-tournament: (h,f) values (1,2),(1,4),(3,12),(1,16),(5,32),(15,120). All modules validated as tournaments. Strongness follows structurally.

## Classification of the transitive second-port signed rails
For B a transitive t-site block, f_B=2^t,h_B=1:
H(t)=(48 f_A+32 h_A)2^t−(2 f_A−h_A).
The negative intercept is always strictly negative. If this is m(2^{t+s}−1) for a fixed odd multiplier m and integer offset s, then
2^s=(48x+32)/(2x−1), x=f_A/h_A≥2.
The fraction strictly decreases from 128/3 to 24, so its only possible dyadic power is 32, requiring x=4 and m=7h_A. Thus plus rails are impossible at the transitive second port, and negative rails are possible iff f_A=4h_A.

In any n-site tournament, the n+1 possible cuts of each Hamilton path inject into the ordered two-color path-partition set, giving f_A≥(n+1)h_A. Hence x=4 implies n≤3. Directly n=1 has x=2, n=2 has x=4, the transitive triple has x=8 and the directed triple has x=4. Precisely the transitive pair and directed triangle work. This completely classifies exact signed-power rails in this specific two-port family with the second port transitive (not arbitrary founders or arbitrary B). In particular the 21 negative rail requires only upgrading the twin pair to a directed triangle; both its h and g scale by 3, so every member of the 7 rail triples exactly.

## Independent extension search and explicit 21 founder
On the exterior of the sole-exit port (nine vertices W without 9), test all single and double edge flips and all 512 one-vertex extensions that remain reachable from exit u=1. 1,113 eligible boards tested (including original); the unique exact -21 intercept with coefficient 21 times a positive dyadic power found by this search is the one-vertex extension mask 491 on W. The new vertex makes a directed triangle with old 3 and 4 and preserves all external contacts. Relabel new vertex 9 and fiber 10. The literal 11-site outgoing masks are:
[1190,160,2042,1523,2019,1472,1411,1280,1027,1515,2].
Using the sole-exit formula P=831,Q=492,Z=159, B=P−Z=672, intercept Q+Z−B=−21. The count is 21(2^{t+5}−1). Expanded literal DP: 1323,2667,5355,10731,21483 at t=1..5, all strong. This is an independent founder (not minimal); the smaller two-apex founders for 21 and 63 were found separately. Direct strong small r=2 witness [48,33,123,35,138,16,59,111] has 63 (independently provided elsewhere; the strong 63 witness plus exact 147,315,651 below covers all small r). My random-search supplied independent strong witnesses:
147 [8,21,153,34,9,215,31,91];
315 [152,25,131,68,236,207,7,74];
651 [484,1,370,39,427,2,186,46,234].
No inference from sampling needed; the formula is exact for any t.

## Second divisibility-seven branch
Modulo 7 the bilinear matrix is rank one:
H(out) ≡ (2 f_A−h_A)(3 f_B−h_B) (mod 7).
In fact H(out)=(2f_A−h_A)(24 f_B−h_B)+56 h_A f_B. Divisibility by 7 holds iff at least one of the two indicated factors vanishes mod 7. This gives a new branch not requiring A to have the special ratio 4. For example B is the strong four-tournament masks [2,12,9,1], having h_B=5,f_B=32; 3f_B−h_B=91. Then
H(out)=7(218 f_A+147 h_A).
For A transitive size a, p=218·2^a+147. Exact prime checks for 1≤a≤24 give p=1019 at a=2 and p=28051 at a=7 (trial division through sqrt p). At a=7, 2 f_A−h_A=255≠0 mod 7, so it is genuinely the second branch. No assertion that the primes on this sequence are infinite or new to the unrestricted spectrum. General B with 3f_B−h_B≡0, or modular joint coordinate choices, can give additional 7p families. This is a rank-one arithmetic condition, not a fixed CRT exclusion of missing counts.

## Archive connections
- [March disjoint path pairs](https://github.com/eliottcassidy2000/math/commit/f8ec56e47d3d92487ce20832788d592d2fc5132e), [first-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f), [literal boundary subspace](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871): endpoint and return obligations remain named through the path skeleton.
- [Universal weighted module path-cover profile](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/tournament-module-exact-universal-weighted-path-cover-profile.md), [seven-founder sole-exit proof](https://github.com/eliottcassidy2000/each-problem/commit/4a7a3911b5ae0d830ffb04b2a98e8b90cc6fa1f9), [two-apex minimum founders 21 and 63](https://github.com/eliottcassidy2000/math/blob/180fbb1dd95a20101eef2bfc4f79d9aa6a5fa819/research/two-apex-constant-fibers-21-and-63-mersenne.md): two independent literal ports are more expressive than one scalar multiplier.
- [Adjacent-descent translation](https://github.com/eliottcassidy2000/translations/commit/27e3536965a0c5a833f81b1abe92c3dbd602bb4e): f_U−(|U|+1)h_U counts the unique failed adjacent-edge cut in permutations with one backward arc.
- [Periodic one-apex signed gap](https://github.com/eliottcassidy2000/math/commit/e8945334f9a1d72e7d706e1a147c7480de966d1b): 7's uniquely closest double gap in the smaller grammar is resolved by a richer grammar, not by ignoring the intercept.
- [Mersenne local 5/10/21 ladder](https://github.com/eliottcassidy2000/numerology/commit/36e0ae05925a19d5e4b013ecafef7576f4e66419): normalized mode and literal structure need separate ledgers.
Next seek a 7p family with small selectable alphabet of two-run profile ratios, or extend the bilinear operator to total color counts and compare the higher-color Jacobi transfer. No unrestricted Chan–Pak, Collatz or Gilbreath claim.
