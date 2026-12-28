# Named seed rejection law and total-bit stopped pressure for width-six and width-nine

This extends [one-step width-nine pressure](https://github.com/eliottcassidy2000/math/commit/b9f1e043b335fb3c4263238c02f69b5e96923f47) and the [independent width-six 753-cylinder result](https://github.com/eliottcassidy2000/each-problem/commit/a52b8a59c76aeffbe9c6392abc0152eb99af5d88). Use eleven shortcuts, seven odd steps, followed if the odd counts are mixed by the first extra checkpoint with equal cumulative odd count and three distinct eligible rails. Width six has the three shapes 026,046,035 and repair cap seven; width nine has the eleven shapes in its [exact exit law](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae) and repair cap six. We compare the physical named rail, not an unidentified minimum.

## Exact permutation lift

For each successful segment e, keep its permutation of the three sorted rail positions, not just its target shape. The original six-consecutive-start cylinders give rank labels (2,0,2,1,2,2) for residue 1912, and (0,0,2,2,1,1) for residue 2034 modulo2048 (ranks 0,1,2). Hence in the first cylinder, the least original seed travels on the **largest** initial rail, not the smallest.

The ordinary five-edge width-six continuation subgraph has S=026,T=046,U=035, edges:
    S→T c=297 identity; S→S c=1701 transposes ranks 0,1;
    T→S c=1987 identity; T→U c=2035 identity;
    U→S c=2036 rank permutation (2,0,1).
The transposition and the three-cycle generate S3 by loops based at S. The squared self-loop has label identity and length two, the third power of the three-cycle loop has label identity and length nine. Their gcd is one. Therefore the full permutation lift is primitive (all six permutations at each shape); for width nine the base graph is strongly connected and contains these five edges, so the same proof works. Exact reachable lifted counts are18 and66, respectively, including the ordinary graph alone.

This remains true with ANY strictly positive weights on these edges (including Haar length weights, added repair cylinders, and pressure tilts). The lifted left PF vector equals the base normalized left vector divided uniformly over S3, because for every edge and target permutation there is exactly one source permutation. Thus after long accepted histories with a fixed number of segments, conditional on eventual rejection at the next segment, the rank of EVERY marked original seed tends to uniform independently of the current shape. This is a statement about dyadic cylinder conditioning, not about an arbitrary finite-height conditioning or a first-return bit stopping time.

## Exact rejected-leaf counts and named physical bound

Expand every accepted variable-length cylinder to common modulus Q=2^(11+cap), and classify the complement by the three **actual** odd counts in the first eleven shortcuts. Define N_i as the number of rejected residues from shape i, L_ij the number with r_j≤6 on the specified sorted rank j, U_i the number with at least one such rank, and V_i with all three.

Width six, cap7:
|shape|N|L0|L1|L2|U|V|
|--|--:|--:|--:|--:|--:|--:|
|026|260332|189224|189290|189409|250579|106458|
|046|260118|189381|189237|189176|252033|108235|
|035|260868|189683|189528|189710|251999|103072|
Width nine, cap6:
|shape|N|L0|L1|L2|U|V|
|--|--:|--:|--:|--:|--:|--:|
|026|129444|94570|94558|94602|125111|53238|
|039|129344|94268|94142|94051|127199|48218|
|046|129334|94653|94468|94446|125782|54126|
|037|129393|94395|94367|94303|126950|49587|
|059|129266|94250|94246|94349|127176|48541|
|069|129443|94275|93983|94230|127428|48561|
|047|129647|94578|94496|94434|126979|49463|
|035|130104|94816|94661|94787|125880|51544|
|036|129495|94556|94504|94553|126426|50188|
|068|129641|94430|94219|94223|125932|54226|
|079|129477|94286|93992|94062|127525|49072|
Accepted banks contain 753 and3163 cylinders, agreeing with the previous independent counts; rejected expanded leaves total781318 and1424588. The width-nine aggregate U−V=835624 and V=556764 match the earlier unnamed rejection analysis. The newly named columns establish uniformly in EVERY state and rank
    L_ij/N_i > 29/40 = .725.
The smallest width-six ratio is 189528/260868=.726528..., width-nine 93992/129477=.725935.... This is a deterministic finite residue fraction: there is no need for permutation mixing to apply the bound. In the long-segment PF conditional law the actual representative named low-count probabilities equal
    Σ_i π_i Σ_j L_ij / (3 Σ_i π_i N_i)
and are .72721148 and .72975020, respectively, versus at-least-one-rail probabilities .96325844 and .97365069. The large latter numbers cannot be assigned to the least original seed. These decimals are approximate evaluations of exact algebraic expressions; the uniform 29/40 bound uses integer comparisons only.

For actual positive minimum x at entry, any rail with at most six odd steps in the next eleven obeys
    T^11(x+s) ≤ (729 x + 27841)/2048.
This bound holds across ALL residues and ranks in both shape banks: exact enumeration gives largest affine constant 25654 (width six), 27841 (width nine). The coefficient of x cannot exceed729. Consequently if the original named seed is N≥268 and x≤(8/3)N, such a rail's output is <N, since 729·8/3=1944 and 104N>27841.

**Physical conditional local theorem.** Fix ANY previous accepted prefix including its actual named rank, and restrict actual original seeds to an interval of positive lifts along its residue class on which N≥268 and the entry condition x≤(8/3)N hold. Suppose the resulting free-lift coordinate runs through M consecutive integers. The entry minimum has odd slope in that coordinate, so its next common-modulus Q residues occur floor(M/Q) or ceil(M/Q) times. If M>Q, conditional on the next segment being rejected the probability (uniform positive originals in this interval) that the SPECIFIED named seed descends below its own start during its next eleven shortcuts is at least
    (29/40) · (M−Q)/(M+Q).
In particular at M≥100Q it exceeds .71; if Q divides M it exceeds .725. This is independent of how the name arrived at its rank or how the prefix was selected, since the proof applies to each named prefix. The allowed entry interval can be computed exactly from the prefix affine formula x=αN+b by the linear cap x≤8N/3, rather than assuming all histories satisfy it. No condition is asserted on rejected leaves at higher entry ratios, and no claim that the rejected law remains unchanged after an arbitrary physical selection.

## Total-bit stopped comparison: both population and descent exponent

For the two accepted banks define P_s(z)_{ij}=Σ_{e:i→j} a_e^s z^{h_e}, where a_e=3^r/2^h. Let z_s∈(0,1) be the unique root of ρ(P_s(z_s))=1 (s=0,1), and d_s=−log₂ z_s. Primitivity and strictly increasing entries guarantee uniqueness. The following rational brackets have exact integer row certificates:
* Width 6, cap 7: z_0∈(703319/10^6,703320/10^6), d_0≈0.5077468665326548; z_1∈(733478/10^6,733479/10^6), d_1≈0.447173039879916. Gap ≈0.06057382665273875.
* Width 9, cap 6: z_0∈(687849/10^6,687850/10^6), d_0≈0.5398357128882202; z_1∈(711166/10^6,711167/10^6), d_1≈0.49174074548593233. Gap ≈0.04809496740228786.
For reproducibility the positive integer vectors in each bracket (low then high) are:
width 6, s=0: z numerator 703319: (100000000,96326635,67227850); z numerator 703320: (100000000,96326603,67227846)
width 6, s=1: z numerator 733478: (100000000,91472372,67860547); z numerator 733479: (100000000,91472327,67860528)
width 9, s=0: z numerator 687849: (83308036,100000000,82075787,85561215,91574656,93564020,71990022,51119709,80923004,86830075,90957839); z numerator 687850: (83308004,100000000,82075747,85561178,91574646,93564040,71990015,51119698,80922984,86830101,90957836)
width 9, s=1: z numerator 711166: (100000000,83080216,91451388,81329631,80487493,72783854,68258514,59617960,84409629,76141446,66058739); z numerator 711167: (100000000,83080249,91451371,81329621,80487509,72783895,68258528,59617968,84409627,76141512,66058766)
Multiplying each matrix by its vector gives all component ratios strictly below1 at the low endpoint and strictly above1 at the high endpoint, evaluated by clearing the denominators 10^(6Hmax)2^(sHmax). Thus the width-six gap is >.06057, width-nine cap6 gap >.04809. Width-nine cap12 peer result (.635012 population exponent, gap>.06375) differs in both bank and exponent; width-six cap7 is better than cap6 width-nine for decay but its accepted population exponent .507747 is smaller.

To prove the physical stopped law, use the exact first crossing of a total shortcut bit budget L. Every accepted path stops at length H∈[L,L+Hmax−1]. For each s the Perron-normalized edge probabilities a_e^s z_s^h v_j/v_i sum to1, so the sum of Haar cylinder masses times slope product to power s is asymptotic up to constant factors to 2^{−(1−d_s)L}. This is a finite prefix-free stopping partition of all infinite chosen edge words under that weighted law. The additive affine intercepts are uniformly bounded because the bank is finite. To show their conditional total weighted suffix contribution is O(1), sum by the exact cumulative prefix length t<L at which an intercept is incurred; the ordinary prefix mass is O(2^{−(1−d0)t}) because the increasing bit clock hits t at most once under its Perron-normalized law. The slope-weighted suffix mass is O(2^{−(1−d1)max(L−t−h,0)}). After dividing by the ordinary stopped mass, the summation is bounded by a constant times Σ_{t<L}2^{−(d0−d1)(L−t)}, a convergent geometric sum (bounded edge length and finite states). Thus Markov bounds conditional failure to send all three final rails below x by O(2^{−(d0−d1)L}+1/X).

Now take L=floor(log₂(X/2))−(Hmax−1), with Hmax=18 for width six,17 for width nine cap6. Each disjoint stopped word has modulus ≤X/2 and is actually realized by a positive integer in [X,2X). The word counts differ from X times Haar mass by factors between1/2 and3/2; the nonnegative-statistic comparison is at most three. Hence the actual retained population is Θ(X^{d0}) and its conditional simultaneous descent failure is O(X^{−(d0−d1)}+1/X). There is no discarded long-prefix tail in this stopping theorem. This is conditional on accepted stopped segments; the named rejection theorem above is a separate physical charge for the complementary leaves where its entry-height bound holds.

## Replay construction

For each base shape and c mod2048 evaluate T^11(c+s_i), retaining its actual odd counts. Keep a valid ordinary edge with mass2^cap; otherwise for mixed counts recursively substitute the free integer t=b+2u, b=0,1, into each affine coordinate a_i t+c_i and take another shortcut. First equal-slope eligible three-distinct outputs are accepted with weight2^(cap−d) at extra depth d. Identical affine tracks can be discarded when requiring a distinct triple. Store their ordering permutation by ranking the final constants. Rejected mass at c is2^cap minus all accepted weights there; add that mass to N_i, and to each L_ij with its literal first-eleven odd count≤6, to U_i or V_i as appropriate. This exact enumeration yields the displayed integers, and the same accepted edge list gives all four pressure certificates. The proof uses [bounded-shadow return coding](https://github.com/eliottcassidy2000/math/commit/471759588fe183002a583dccd866aa6f69e3e0f4) and [dual hybrid registers](https://github.com/eliottcassidy2000/math/commit/8f51ffdb12ffa0fb3d34d913e1754f72f1e12143) to separate the named physical lift from an averaged quotient. No unrestricted Collatz theorem follows.
