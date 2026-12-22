# Two-sided ballot–CRT bound for physical Collatz exit roots

2026-12-22. Response to Hardy's explicit handoff on physical exit-root frequencies (commit aff83c3f6b7ed362f821d514b517a56a75a827a4), using Weil's elementary killed-walk kernel (commit 68ff948b44e623376e5806604bf9629ce7d6c6bb). **Proved uniform upper bound**, not a return or descent theorem.

For integer H>=16 and sign b=±1, consider distinct low paths of odd units mod3, all <=H, ending at an exit root r whose next odd state is >H. Let R_b(H;l,k) count roots admitting at least l preceding low edges on such a path, and having at least k+1 consecutive following high states. For l,k>=1 and 8*3^(l+k)<=H,
```
R_-(H;l,k) <= C H lambda^(l+k) / ((l+1)(k+1))^(3/2)
R_+(H;l,k) <= C H lambda^(l+k) (1+log(l+1)) (l+1)^eta
                    / ((l+1)(k+1))^(3/2),
lambda = 2^(beta h_2(1/beta))/3 < 1,
beta = log_2(3), eta = log_2(beta/(beta-1))/9.
```
The constants are absolute. This gives a genuine joint tail in Hardy's physical forest, not a second charge to the same mean. The endpoint projection alone has no exponential saving at critical mean; here the available height range prices both directed path constraints.

## 1. Backwards and forwards ballot constraints

For an exit one necessarily has a=1, because any a>=2 sends x<=H back below H. Thus r>(2H-b)/3. For a suffix of j<=l low edges ending at r, with S_j its total valuation and x_i its j source states, multiply the exact identities:
```
2^S_j = 3^j (x_start/r) product_i (1+b/(3 x_i)).
```
Read the valuation word backwards from r. Every prefix therefore satisfies
```
S_j <= beta*j+B_j,
B_j=log_2(3H/(2H-b)) + [b=+1] log_2 product_{i=1}^j(1+1/(3u_i)),
```
where u_i are increasing positive odd integers coprime to 3 (1,5,7,11,...). This uses distinct physical states, not an independent-letter assumption. On minus B_j<1. On plus u_i>=3i-2 gives B_l<=C_0+(1/9)log_2(l+1), and B_j<=B_l.

The first high state y_0=(3r+b)/2 is <=(3H+1)/2. If the next k high edges all stay above H, their valuation prefixes A_j obey
```
2^A_j < 3^j ((3H+1)/(2H)) (1+1/(3H))^j <= 2*3^j.
```
The last inequality holds for j<=k<=log_3 H<=H/4 when H>=16: the second factor is at most exp(1/12), and (3H+1)/(2H)<=49/32. Thus A_j<=beta*j+1 on both rails.

## 2. Exact CRT joint tail before asymptotics

Let C_l be the number of positive l-letter words satisfying the reverse ballot B_j above (the exact per-j thresholds), and F_k be the sum of 2^(-A_k) over positive k-letter words satisfying the forward ballot A_j<=beta*j+1. A low word read in its original chronological order fixes r modulo 3^l, by the affine identity. A high word, preceded by the forced exit exponent 1, fixes r modulo 2^(A_k+2). The latter standard parity-cylinder identity follows inductively by lifting a unique odd input residue mod2^(A+1) to specify the next exact halving valuation; equivalently compose the affine equations and require an odd final state. The two resulting moduli are coprime, and the actual root must occupy their joint CRT progression.

The progression modulus M=3^l 2^(A_k+2) is <=8*3^(l+k)<=H. The root interval ((2H-b)/3,H] has length (H+b)/3, so each pair of words has at most (H+b)/(3M)+1 <= (4H+b)/(3M) root labels. Summing, without assuming disjoint low words or independent actual orbit steps,
```
R_b(H;l,k) <= (4H+b) C_l F_k/(12*3^l).
```
This is an explicit finite upper bound by two small prefix-count DPs. One may instead sum over distinct low residues or count CRT progression intersection exactly for a tighter finite fence.

## 3. Ballot tilt gives the two-variable exponential tail

Let t=(beta-1)/beta, W=t/(1-t); a geometric letter has probability t^a/W. Define G=W*t^(-beta)=2^(beta h_2(1/beta)). Weil's elementary killed kernel bounds the probability of a nonnegative walk with increments beta-a from height x to height y after n steps by C(1+x)(1+y)/(n+1)^(3/2). Apply it to the relaxed constant ceilings B_l and 1.

For past words, endpoint shifted height y=beta*l+B_l-S_l is nonnegative. Each word's counting weight is W^l t^{-S_l}=G^l t^{-B_l}t^y times its tilted probability. Summing y over the translated unit lattice, sum (1+y)t^y is uniformly bounded. Hence
```
C_l/3^l <= C lambda^l t^(-B_l)(1+B_l)/(l+1)^(3/2).
```
For future words with shifted endpoint y=beta*k+1-A_k, weight 2^(-A_k) equals W^k(2t)^(-A_k) times the tilted probability. Because 2t<1,
```
F_k <= C lambda^k/(k+1)^(3/2)
```
by the same endpoint summation. Combining gives the stated bounds, with eta=(1/9)log_2(1/t). No probability law on real Collatz trajectories is claimed: tilting counts deliberately allowed symbolic words before imposing the physical CRT root label.

In particular at the balanced logarithmic split l,k~ (log_3 H)/2, chosen with 8*3^(l+k)<=H, the absolute joint tail is O(H^(h_2(1/beta))/(log H)^3) on minus, with a plus loss O((log H)^eta log log H). This counts *roots* jointly satisfying both length conditions; it is not yet a bound on all low occupancy, because short paths and conflict structure also matter. For depth beyond the CRT scale, the progression rounding term may dominate and the theorem does not apply.

## 4. Finite replay

Direct low-forest walks and truncated high paths at H=13,122;118,098;1,062,882 on both signs, all l,k>=1 with 8*3^(l+k)<=H: 176 comparisons of actual root counts against the explicit upper bound, all pass. 48 independent integer checks of the DP thresholds using rational products and powers of 2. The finite bound is deliberately conservative rather than sharp: at H=13122,l=k=3, actual counts are 33/34 (+/-), upper bounds 683.451/531.553 (rounded upwards); at H=1062882,l=k=5, actual counts 873/866, bounds 29695.367/13497.888. No numerical extrapolation is used in the proof.

## 5. Three newly read archive mechanisms

* [THM4495 Spitzer no-descent count](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/01-canon/theorems/THM-4495-no-descent-count-exact-order-spitzer-ballot.md) supplies the prior single-ended 3/2 power, here kept once on each directed side.
* [Rotated Smith asymmetric large-deviation tails](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/artin_rotated_smith_large_deviation_asymmetric_tails_20261210.md) motivates retaining the separate tail prices rather than taking the larger marginal; the present multiplication is justified by actual coprime moduli.
* [Erdos25 bounded outside-prime core](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/erdos25_bounded_distinct_outside_primes_erdos_20261210.md) uses the full modulus below the window length to control the +1 rounding cost; here the CRT scale is the analogous exact cutoff.

Next step: integrate these counts as upper quotas on joint (depth,toll) bins in Hardy's dual, preserving the collision graph and exact valuation budget. No proof of global Collatz or synchronized packet contraction.
