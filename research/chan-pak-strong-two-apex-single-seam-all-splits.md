# Strong two-apex single-seam gluing and complete split-width repair

Combines [Euler's product hits](https://github.com/eliottcassidy2000/math/blob/70e644a2c4fe7dcaa0c0706007c44c3575c05085/research/euler-chan-pak-two-apex-product-gap-hits.md) with [Hadamard's four-integer terminal bank](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md). A single reversal between the two named apexes makes the ordered join strong and changes the product into a precise dot product of two two-dimensional registers. A three-total-width cutoff makes all choices finite.

## 1. General seam law

Let A,B be tournaments with marked vertices a,b. Start with every cross arc A→B, then reverse just a→b to b→a. Let H_A,H_B be Hamilton path counts, e_A the count of paths on A ending a, s_B the count on B starting b. Define
```
L_A = Σ_(X⊆A−a) H(A[X]) · #paths on A−X starting a,
R_B = Σ_(Y⊆B−b) #paths on B−Y ending b · H(B[Y]),
```
including the empty path count1. Then exact Hamilton count of the seam join is
```
H = H_A H_B − e_A s_B + L_A R_B.
```
A path without the reversed arc has the ordinary ordered join form, excluding precisely e_A s_B old paths using a→b. A path using b→a has a unique decomposition A-prefix, B-prefix ending b, A-suffix starting a, B-suffix, where the outer segments may be empty. Both subsets are independent since all other cross arcs still point A→B. This proves the product of the two split sums. If both modules are strong, so is the seam join. The operation is not associative without marks, but its marked evaluations factor exactly.

## 2. Two binary shores

Use one-apex modules A and B, the latter the converse of another one-apex word C. The chain word b has b_i=1 for apex→i, and has first bit1, last bit0 so the tournament is strong. Let Bval be its binary integer with first bit most significant. Each shore has register
```
h=1+2Q(b), l=1+Bval.
```
The endpoint path count e_A=1 and similarly s_B=1: without apex all chain vertices must occur in increasing order. To compute L_A, choose the first chain vertex i after a, which must satisfy b_i=1; choose freely any later chain subset to follow it, while all other vertices form the unique A-prefix. Also count the empty suffix. Thus L_A=l and by converse R_B=l_C. Hence
```
H = h_A h_C + l_A l_C − 1.
```
This gives a strong tournament whose feedback vertex number is at most2. If the all-one-apex membership test excludes its count then its feedback vertex number is exactly2.

The simplest words 1 followed by r zeroes have h=l=N+1, N=2^r. The seam gives H=2N²+4N+1, in the endpoint gap. At r=6,8,12,16,17,20 the complete all-width one-apex test excludes this value; at r=6 H=8449. Another exact family marks a single additional bit i in the first word, j in the second, with i+j=r+2. For i,j in [2,r−1], put l=2^(r−i), t=2^(i−1); then the first register is (N+1+l−t,N+1+l), and the second is (N+1+t/2−2l,N+1+t/2). Their dot product minus1 equals
```
2N²+4N+1 + 3N/2−2l²−t²/2.
```
Taking the nearest reflected offsets for odd r and distance1 from the center for even r gives 2N²+(17/4)N+1 for odd r≥5 and 2N²+(27/8)N+1 for even r≥6. Both hit the interior, and direct Hamilton-path dynamic programming at r=5,6 agrees (2185 and 8409). The all-width one-apex exclusion occurs for this second family at r=5,8,10,13,14,18,19,20.

There are further even-r shifted mirror families: radii ±1 about (r+2)/2, both shores, give H=2N²+2(g+1)²−1 where g=5·2^(r/2−2); using just the center singleton on one shore instead gives H=2N(N+1)+2h(g+1)−1 where h=2^(r/2−1). The four formula families all stay inside the gap for r≥6. This is a literal four-register comparison: the diagonal sum is the old one-apex count, the off-diagonal component retained is independent binary reachability.

## 3. Complete split-width sweep

If a,c are reduced chain widths of the two strong one-apex modules, then h<2^a, l<2^a, l>2^(a−1), and likewise on c. Therefore 2^(a+c−2)<H<2^(a+c+1). An H in the gap 2N²+3N+1 to 2N²+9N/2+1 can only have a+c∈{2r+1,2r+2,2r+3} for r≥5. All splits a,c≥3 need testing; symmetry exchanges a,c. Search exact H using all binary integers B with first bit1 and last bit0. This *completely* enumerates the single-seam family across arbitrary widths.

We reproduced the one-apex plus terminal-bank counts (including the two size-three signatures) and tested their remaining targets. The seam bank has the following independent contributions:

| r | misses after one-apex + terminal sizes 3,4 | further repaired by full seam sweep | remaining |
|---:|---:|---:|---:|
| 5 | 2 | 0 | 2 |
| 6 | 3 | 1 | 2 |
| 7 | 1 | 0 | 1 |
| 8 | 7 | 4 | 3 |
| 9 | 10 | 6 | 4 |
| 10 | 27 | 21 | 6 |
| 11 | 63 | 49 | 14 |

At r=10 the new strong family fills 21 of the terminal bank's 27 residuals. Remaining: 2100381, 2100537, 2100845, 2100917, 2101225, 2101345. At r=11 it fills 49 of 63, remaining: 8394867, 8394907, 8394945, 8395371, 8395377, 8395985, 8396133, 8396187, 8396221, 8396313, 8396337, 8396597, 8397239, 8397817. These are misses of the three specified banks only: Shannon's separate short reversal is not counted here.

For reproducibility, the new r=10 and r=11 witnesses are (H, binary integer A, binary integer C). The second module takes the converse word of C:
```
2101229 8 120176
2100405 12 100946
2101581 22 63658
2101525 22 64026
2100533 26 47272
2100989 26 48260
2101631 30 45160
2101237 48 22352
2101571 56 20104
2101047 96 12268
2100329 120 10036
2101107 228 5946
2101675 238 6306
2101501 354 3560
2101273 358 3800
2101743 486 3174
2101759 684 1916
2101591 18 66772
2101723 20 68542
2101707 78 17796
2100347 532 2216
8396387 8 470560
8396405 8 472160
8394875 8 483400
8397427 10 491082
8396241 10 504826
8396299 10 506502
8397173 12 436982
8396215 12 451518
8396237 14 408646
8396351 14 429182
8397147 22 235540
8395897 22 238860
8396471 22 250418
8397709 22 250674
8395695 22 255466
8397025 24 188324
8394997 26 208562
8396357 28 180668
8396723 30 193890
8396397 30 206454
8394975 40 109000
8396007 42 125660
8397209 44 116834
8395873 46 125058
8395147 46 128394
8396881 48 102578
8395511 50 101188
8394973 58 93228
8396081 102 57482
8395689 126 51534
8396193 168 27748
8396533 178 27520
8397781 196 29502
8397489 374 15076
8397193 382 14832
8396019 404 12668
8395313 422 14234
8396189 746 7754
8395307 1394 3852
8396947 1692 3170
8396309 1752 2882
8397431 1788 2852
8397761 16 289106
8397007 20 269550
8397105 312 16650
8395703 322 16572
8396107 370 16606
8395875 570 8960
8395249 1064 4176
```

Draws on the old matrix/tournament tiling duality, the marked diagonal glue from arithmetic tensors, the two shore Ferrers correction, and the pairwise/self-converse distinction (converse turns an end read into a start read). It also realizes the earlier 3+1 hidden tetrahedron of four sufficient integers without dropping the marked paths. Strong two-apex construction and exact finite coverage are proved; eventual full coverage remains open.

## 4. Combining the independent five-terminal bank: full closure at r=11

Euler's [five-terminal signatures](https://github.com/eliottcassidy2000/math/blob/22143bfecf1dba8678a3f08613dc21bc07572416/research/euler-chan-pak-five-terminal-bank-closes-small-gap.md) give 62 of the 63 remaining size-four-bank misses at r=11. Exactly one survives: **8,394,997**. The strong seam sweep above already gives H=8,394,997 with A=26, C=208562, binary words 11010 and 110010111010110010 (take converse of the latter). Thus **the combined bank closes all 1,535 odd targets inside the endpoint gap at r=11**. This is one further dyadic level, not an all-scale result.

Five-terminal witnesses for the 62 restored values (H, lex edge mask, marked mask, binary chain integer):
```
8396723 1014 29 146874
8397007 1014 29 153195
8396237 1015 16 408646
8396351 1015 16 429182
8396313 1015 16 435105
8396241 1015 16 463845
8395875 1015 16 475085
8396187 1015 16 526503
8396189 1015 8 262556
8396597 1015 8 294361
8396471 1015 24 172752
8396215 1015 24 173768
8394907 1015 4 381866
8397431 1015 4 388614
8395695 1015 4 424745
8397173 1015 4 432889
8394867 1015 4 459773
8396019 1015 4 517535
8395873 1015 20 212272
8397105 1015 20 217188
8395249 1015 20 245989
8397781 1015 12 190437
8396947 1015 2 522058
8394973 1015 2 560206
8397489 1015 2 612713
8394975 1015 18 253592
8395313 1015 18 259444
8396533 1015 18 288721
8395703 1015 18 307325
8397147 1015 18 335871
8395689 1015 26 163179
8396107 1015 22 182286
8397209 1015 14 146194
8396387 1015 1 470560
8396405 1015 1 472160
8394875 1015 1 483400
8396397 1015 1 836935
8395511 1015 17 272892
8397239 1015 17 282426
8396881 1015 17 334599
8396299 1015 25 148788
8395897 1015 21 188222
8396007 1015 13 147970
8396133 1015 3 421031
8397427 1015 3 436383
8396081 1015 27 140311
8397025 1015 7 209998
8395985 1015 23 147970
8395377 1019 16 252285
8395307 1019 26 180149
8396337 1019 26 185551
8395371 1019 17 204844
8397709 1019 19 187001
8396221 1013 17 249355
8397761 1013 12 237659
8397193 1013 13 156064
8394945 1013 2 575238
8396193 1013 7 231990
8395147 1013 14 168156
8396357 1021 30 195381
8396309 1011 8 329857
8397817 1011 24 157622
```
The complete one-apex chart gives strong witnesses because its reduced word begins with 1 and ends with 0. The additional terminal witnesses are reachable by construction; the size-three/four bank may be restricted to the reachable variants without changing the earlier residual totals (Euler's independent census). Thus the combined r=11 conclusion can be checked using the explicitly reachable representatives too.
