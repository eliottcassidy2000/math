# Exact hidden top-XOR budget for four through eight named cube words

Extend [Euler's four-name width budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15aba4cd380de1324edbf5bef189cdd0401e9dad/sources/witt-four-name-overlap-exact-width-distance-budget.md) and [Shannon's top-overlap kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/72a2681f3a544c6c1e65a7394d1438b46f055edf/abstract-concepts/witt-cube-orbit-last-overlap-sharp-width.md). Translate one of q named points to zero, where 4≤q≤8. Fix width n and minimum pair distance d. Keep the weights of **every proper subset XOR of the q−1 nonanchor points**. The only unreported coordinate is the full nonanchor XOR weight. (For four names this agrees with the four-word XOR.) Then its maximum difference between two compatible labelled cube orbits is W times
```
min(floor(n/W), floor((a n − b d − c ε)/(aW−bW/2))),
W = 2^(q−2),  ε = d mod 2,
```
provided n≥ceil((b d+c ε)/a). The coefficients are

| q | a | b | c |
|---|---:|---:|---:|
| 4 | 4 | 6 | 2 |
| 5 or 6 | 3 | 5 | 2 |
| 7 or 8 | 12 | 21 | 9 |

Below the displayed feasibility threshold even one q-name code of minimum distance d is impossible. Every integer number of hidden units up to the maximum is attained. The even-d constructions can be required to have all words of the same parity.

## The ordinary width cost for q≤8

Let L_q(d) be the shortest binary width supporting q words at minimum distance d, with L_q(0)=0 (unconstrained residual columns). Each coordinate is a cut of the q labels and contributes at most floor(q²/4) to the sum over unordered pairs. If d is odd, each same-weight-parity pair needs at least d+1, and there are at least binom(floor(q/2),2)+binom(ceil(q/2),2) such pairs. This gives L_q(d)≥ceil((b d+c ε)/a), by dividing out common factors in the cut constants.

The matching seeds are elementary:
- For q=4, the length-two set of all words supplies distance one and the length-three even simplex supplies distance two. Concatenate as needed.
- For q=5 or 6, seeds for d=1,2,3,4,5,6 have widths 3,4,6,7,9,10. Use any q distinct words of width three, any q even words of width four, and q words of the binary dimension-three simplex for width seven and distance four. For distance six use the ten balanced cuts: all 2|3 cuts for q=5, and all unordered 3|3 cuts for q=6. Each named pair is separated exactly six times in either inventory. Puncture one column of the distance-four or distance-six seed to get the corresponding odd distances. Concatenate the ten-column period for every further six distance units.
- For q=7 or 8 use the same seeds of widths 3,4,6,7 for distances 1,2,3,4 and concatenate the seven-column simplex period for every further four distance units.

All the even target seeds have even pair distances, so they are same-parity after translating the anchor.

## Peel off exactly what the proper XORs miss

The two column histograms differ by t times the sole missing Walsh character (−1)^weight(column), with t an integer. Remove |t| copies of the appropriate parity bank from each histogram; the residual columns are identical. A bank has W columns and supplies W/2 units of distance to every pair of names, since the parity character of the tested singleton or pair is different from the full character. Each bank pair changes the missing XOR by exactly W, leaving all proper XOR weights unchanged.

Consequently t≥0 is possible exactly when
```
n ≥ Wt + L_q(max(d−Wt/2,0)).
```
Necessity is the common-column decomposition. To attain it, concatenate the two alternative parity banks, then an optimal common residual code, pad with common zeros, and translate the named anchor to zero. For positive residual distance its oddness is ε because W/2 is even. Rearranging gives the stated floor formula; if the residual is zero the second floor inequality is automatic under n≥Wt. This proves the endpoint and all intermediate hidden gaps.

For example, five words at separation six need width ten if no overlap is hidden, but need width twelve to hide eight units. The two banks spend eight columns and leave a four-column common code of distance two. This is a labelled cube-orbit budget, not an indistinguishability claim under only pair reports for q>4, and not a gluing theorem.
