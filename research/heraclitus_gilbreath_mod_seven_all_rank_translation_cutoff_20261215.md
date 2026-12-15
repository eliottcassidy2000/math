# Mod-seven tent: the exact translation cutoff at every rank

Let F(s) be the width-17 admissible minimum, and let the lowest-slope word w* be 9558, 1639 or 12700 according to the [three wheel phases](https://github.com/eliottcassidy2000/math/blob/3f32b9025ba66b1e198240336e0b0d9e7635b604/research/ramanujan_gilbreath_prime_seven_tent_three_scale_slopes.md). Keep different positive translations of one signed word as different packets. At rank K, require that its first K admissible translations all strictly precede every other signed word. In the spirit of [the mod-five rank cutoff](https://github.com/eliottcassidy2000/math/blob/d6f9da5755a4450fbe25685d876acdf327b2b590/research/gilbreath-mod-five-tent-all-rank-translation-cutoff.md), the least scale from which this holds permanently is
```
S_K = 1 + 12155 (2 + 21 floor((119 K − 25)/21)),    K ≥ 1.
```
The first four cutoffs are 1,045,331; 2,576,861; 3,853,136; and 5,384,666. The first agrees with the [concurrent exact rank-one census](https://github.com/eliottcassidy2000/math/blob/24ec1dc57bee6b81558b94fb42d99881722b0e6e/research/ramanujan_gilbreath_mod_seven_exact_cutoff_and_shape_dictionary.md). Every last failure is witnessed by word 12700 competing against word 1639, with normalized scale t≡2 mod 21 and shared wheel factor 12,155. In particular S_(K+3)=S_K+4,339,335: the correction in rank has period three, unlike the linear mod-five cutoff.

## Scale comparison

Use P=255255, D=gcd(s,P), R=P/D, t=s/D, r=t mod R, k=m/D. If A residue classes of k modulo R allow the preferred word, its Kth positive translation satisfies k_K≤R ceil(K/A). If a rival has shape-sum excess δ>0 and first positive normalized translation k', then it can beat or tie rank K only if
```
δ t ≤ 17(k_K−k'), hence s ≤ (17P/δ) ceil(K/A).
```
The [finite wheel census](heraclitus_gilbreath_mod_seven_all_rank_translation_cutoff.js) proves three small facts about the 64 active-wheel masks: every rival has δ≥3; if δ=3 and R is not 3 or 21, then A≥10; at R=3 and 21 the only δ=3 rival is 12700, and A=1 for word 1639. These tests require only whether each local wheel mask is empty and how many classes the preferred mask has, not a scan through increasing K.

For K≥2, a δ≥4 rival outside the dominant calculation cannot last past 17PK/4, using A≥1. A δ=3 rival outside R=3,21 cannot last past (17P/3)(K−1) because ceil(K/A)≤K−1. The witness scale displayed above is at least P(17K/3−43/21), which is strictly larger than both upper bounds for K≥2. Rank one was established by the primitive-ray cutoff certificate. Thus only R=3 and R=21 versus word 12700 can determine the answer.

## Dominant rays

At R=3 the preferred translation residues are {0} and the rival residues {2} in ratio coordinates k/r. At R=21 they are {9} and {8,11}. Multiplication by the unit r gives each actual normalized translation residue. Write k_1 for the smallest positive one of the preferred word, k' the smallest of the rival, and use k_K=k_1+(K−1)R. The last t on each primitive ray satisfies t≤floor(17(k_K−k')/3) and t≡r mod R. Increasing K by three increases its resulting last *scale* by exactly 17P for every ray, so comparing K=1,2,3 suffices. R=21,r=2 wins in all three cases. There k_1=18,k'=1, and the crossing is t≤119K−23. Selecting the last t≡2 mod 21 gives t=2+21 floor((119K−25)/21), with a strict rival win at that t. This supplies both the claimed cutoff and its predecessor witness.

The calculation is an exact ranking of admissible gap packets. It does not assert that any of the ranked translations can occur on actual consecutive primes.