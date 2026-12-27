# Exact nearest signed-power rails at one periodic apex
2026-12-27. Directed spine i→j for i<j, contact b_i=1 for i→apex. All paths counted with their direction. This is a refinement of the periodic-tile recurrence and the one-apex signed-power classification, not a claim about two apexes or arbitrary nonperiodic words.

## 1. Literal count
For a nonempty word w of length n,
H(w)=1-b_0+b_{n-1}+#{i:b_i b_{i+1}=10}+Σ_{j<i, b_j=0,b_i=1}2^{i-j-1}.
The last pre-apex and first post-apex spine sites determine the two increasing runs. If the last pre-apex site i exceeds the first post-apex j, every intermediate site can independently choose its run. If i<j they must be adjacent; the other two possibilities are the apex endpoints. Set H(empty)=1. Leading ones and trailing zeros are source/sink spectators. Reversal and complement together preserve H. The parity is also the classical Rédei theorem (Grinberg–Stanley, https://arxiv.org/abs/2307.05569).

## 2. Nonconstant period
For p letters set R=2^p,D=R-1,X=Σ b_i2^i,Y=Σ b_i2^{p-1-i}, I=within-tile weighted inversion sum, T=cyclic 10 count. Repeating the tile t times between fixed boundary words yields H_t=A R^t+B t+C. Pairs of sites in distinct tile copies at distance d copies contribute X(D-Y)R^{d-1}; sum with t-d multiplicity. Boundary-to-tile pairs give geometric sums only. Therefore
B=I+T-X(D-Y)/D=T-Σ_{d=1}^{p-1}2^{d-1}N_d/D,
where N_d counts cyclic zero-to-one pairs forward distance d. Both arcs cross a wall, so N_d≤T min(d,p-d). Summation gives
B≥T(2^{floor(p/2)}+2^{ceil(p/2)}-2)/D>0.
Balanced two-run tile attains equality; equality at d=floor(p/2) requires T=1 (N_d≤min(total zeros,total ones)), and balanced counts. This rules out every pure signed-power rail for nonconstant tiles even with fixed boundaries. The case p=1 is constant.

## 3. Constant tile and exact intercept spectrum
By reverse-complement it suffices to insert zeros. Absorb fixed neighboring zeros into their length n, leaving U empty or ending 1, V starting 1 (if V empty there is no growing count). Write L=Σ_{j in U}(1-b_j)2^{|U|-1-j}, d=Σ_{i in V} b_i2^i, e=L+1. Both d and e are odd. For n≥1, direct count gives
H(U 0^n V)=de 2^n+C, C=H(U)+H(V)-d.
Indeed cross U-to-V inversions contribute Ld2^n, block-to-V contributes d(2^n-1); endpoint and adjacent contributions give H(U)+H(V). The empty-U convention works by the first endpoint. If original rail is m(2^{pt+s}±1), m odd by parity, absorption forces the normalized exponent to equal pt+s because de and m are odd; then de=m.

Drop source/sink spectators. U is uniquely encoded by complement of the big-endian bits of e-1 (empty for e=1), while V is the little-endian bits of d (w_d). By reverse-complement H(U)=H(w_{e-1}), with w_0 empty. Thus **the exact set of intercepts at odd multiplier m** is
{ C_d=H(w_{m/d-1})+H(w_d)-d : d divides m }.
Each split is realized with literal fixed boundaries. No hidden sign or boundary data remain. For m=1 both extreme formulas below agree, C=1.

## 4. Extremal split theorem (new)
For odd d≥1, w_d starts 1. Every later one at i has its inversion contribution bounded by 2^{i-1}-1, because site 0 is one. Final-one plus number of descents is no larger than the number of ones. Hence H(w_d)≤(d+1)/2. For even e-1>0 the word starts 0; every one at i≥1 has a literal zero at site 0, contributing 2^{i-1}, and both endpoints contribute 1. Therefore H(w_{e-1})≥(e+3)/2 for e≥3. Also H(w_{e-1})≤e, by bounding every one by 2^i-1 and using the endpoint and run count; H(w_0)=1.

For m>1, the maximum is uniquely d=1: C_1=H(w_{m-1})≥(m+3)/2, whereas for d≥3, C_d≤e-(d-1)/2≤m/3-1.
The minimum is uniquely d=m: C_m=1+H(w_m)-m≤(3-m)/2. Every proper divisor d≤m/3 has C_d> -d≥-m/3. For m≥9 these inequalities separate strictly. For m=3,5,7 only the endpoints occur and direct count confirms. Thus
**C_min=1+H(w_m)-m; C_max=H(w_{m-1}).**
Nearest gaps to signed targets at the exact matched leading coefficient are g_-=1+H(w_m) and g_+=m-H(w_{m-1}). Every gap is attained by an explicit constant-block one-apex family. For minus, the gap is always ≥2 and equality iff w_m all ones, i.e. m=2^k-1. Indeed any intervening zero in a word beginning and ending 1 adds a nonzero inversion as well as a descent, so H>1. For plus, write S the positions of ones in w_{m-1}. The exact missing mass is
g_+=#{adjacent pairs in S}+Σ_{j<i in S}2^{i-j-1}.
This follows by subtracting the literal weighted inversion sum from Σ_{i in S}(2^i-1), and using runs=ones-adjacencies. Hence g_+=0 iff |S|≤1 (m=1 or 1+2^k); g_+=2 iff |S|=2 and their distance is 1 or 2. Three or more ones contribute ≥3, and even parity excludes 3. In particular **7 is the unique odd multiplier with both signed gaps exactly 2**, since m all ones with m-1 having exactly two ones forces m=7. At m=21 the minus/plus gaps are 10 and 2. At m=63 they are 2 and 30. These do not prove an unrestricted rail obstruction.

Table m : (C_min,C_max;g_-,g_+)
3:(-1,3;2,0), 5:(-1,5;4,0), 7:(-5,5;2,2), 9:(-3,9;6,0), 11:(-7,9;4,2), 13:(-7,11;6,2), 15:(-13,9;2,6), 17:(-7,17;10,0), 21:(-11,19;10,2), 63:(-61,33;2,30).
Internal proof check: 65,504 nonconstant words through p=15 satisfy exact integer wall tariff; 16,256 normalized boundary pairs of lengths ≤7 checked at n=1,2,3, 203 plus-equality pairs and no minus. A scan of odd m<10,000 confirms the extremal split inequalities; the analytic proof above is independent of the scan.

## 5. Archive map
- June first-return/loop equation https://github.com/eliottcassidy2000/math/commit/aaa4dae7d0bdf862420a947e35e82c2d889ef227 : literal two contacts vs a projected recurrence.
- Pascal boundary charge https://github.com/eliottcassidy2000/math/commit/41b5676fe93573ec3da659d5763350f5f487e09d : endpoint terms separated from recurrent bulk.
- Sharp discrete apex obstruction https://github.com/eliottcassidy2000/abstract-structures/commit/1b2793f5164c925a37ae46cb238faac7ac98fdd9 and modular apex universality https://github.com/eliottcassidy2000/abstract-structures/commit/d4fa713d90780f777e8e88acca790e34f3fe6065 : fixed boundaries matter; a modular image does not settle literal intercept.
- Mersenne canonical gate classification https://github.com/eliottcassidy2000/each-problem/commit/2af9d8e706a43ec652284e2b2fa90ab0b22f486a and Mersenne second-bit gap https://github.com/eliottcassidy2000/each-problem/commit/36250fc71cdd43cd570ac0178eeb19211acaa64c : compare extremal radix decomposition, not a theorem equivalence.
- Adjacent-descent run-cover translation https://github.com/eliottcassidy2000/translations/commit/27e3536965a0c5a833f81b1abe92c3dbd602bb4e and Mersenne carry index https://github.com/eliottcassidy2000/numerology/commit/44b76be1ff8af98c5849018e6ccdb9371c73177c : retain order and carry labels. The 7/21/63 ladder now has an exact signed deficit signature in this restricted grammar; numeric sightings alone are not theorem connections.

Next: two-apex periodic transfer may generate signed cancellations, so one needs the full ordered two-apex boundary register, rather than just the leading exponent. Can a sharp two-apex signed-gap theorem be proved without imposing a common contact tile?
