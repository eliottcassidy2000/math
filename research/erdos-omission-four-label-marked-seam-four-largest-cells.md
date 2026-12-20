# Four-label carry: the four largest marked cells

[Euler's stationary ranking](https://github.com/eliottcassidy2000/math/blob/f0fa7ef9ef50723b7783564b515ed9aa6ca38027/research/euler-omission-four-label-sharp-run-and-runner-up.md) is invariant under bit complement. The actual near-worst chart starts at raw level 1; also keep the integer part c of the deficit. These changes move both maximizers to the two sides of the *interior seam at 1*, and break the next tie.

For every binary depth h≥3, the first four marked cells in descending order are
```
0 | 1^h    and    1 | 0^h     (tied);
0 | 10^(h−1);
0 | 01^(h−1).
```
Here c | word denotes the interval with integer part c and fractional prefix word. In units of (3/4)^h their masses respectively are 13/36 (twice), 13/54 + (1/8)(2/3)^(h−1), and 13/54. No other cell ties any of these four. The two fractional prefixes of the maximizers are far apart on [0,1], but the marked intervals are physically adjacent: they are [1−2^(−h),1) and [1,1+2^(−h)). Their combined mass is exactly (13/18)(3/4)^h, in contrast to (3/4)·2^(−h) at the true lower endpoint.

## Proof

Use the [integer carry matrices M_0,M_1 and reversal J](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md). With zero-based state indices the normalized marked mass is e_c^T M_word w/(4·6^h), where w=(3,1,2,2,1,3)^T. For Euler's comparison vector v=(8,3,2,6,2,6)^T, w≤v/2 and w≤Jv/2. Therefore his run certificate bounds any r-run marked cell by (5/9)^r in these units: the relevant entry of v or Jv is at most 8. In particular three or more runs give ≤125/729<13/54.

For one run, direct multiplication gives the two tied winners for h≥2, and 0|0^h has mass (3/4)(2/3)^h, already below 13/54 for h≥3. The remaining word 1|1^h is impossible. The tie also has an exact geometric reason: under reflection of the hidden coordinates, the row after reading the first 1 on 0|1… is 4(e_3+e_4)^T, versus 4e_3^T after the first 0 on 1|0…. The extra e_4 row vanishes on the next zero. This reflects the adjacent seam cells, not the whole probability law.

For two runs write a,b for their lengths. If a,b≥2, every normalized power M_i^k/6^k is entrywise nonincreasing for k≥2, by the run calculation. Reduce both lengths to two. The four normalized values, in order c=0/1 and initial bit 0/1, are (832,496,496,0)/5184, all less than 13/54. If b=1 then h≥3 forces a≥2; reduce a to two. The respective normalized values are (192,104,104,0)/864, again too small.

It remains that a=1,b=h−1≥2. From c=0 and initial bit 0, e_0^T M_0=4e_0^T makes this precisely 2/3 of the normalized constant-one winner. From c=0 and initial bit 1, reflecting gives the initial row 4(e_3+e_4)^T described above; for this *switched* second bit undo the reflection so that the two rows in the M_0^b computation are e_2 and e_1. The e_2 contribution is 12·4^(b−1); the e_1 contribution is 208·6^(b−2). Dividing by 4·6^(b+1) gives 13/54 + (1/8)(2/3)^b. From c=1 and initial bit 0 the switched contribution uses just 4e_2 and is therefore strictly smaller than 13/54. From c=1 and initial bit 1 the row is zero. This finishes the ranking.

Archive transfers: [the atlas's marked pencil](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps named sides when a scalar report identifies them; here r=1 is the named seam. The [four-label interval law](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md) separates the actual origin from the apparent fractional endpoint. The [physically marked prime-wheel starts](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) similarly distinguish prescribed proximity from statistics in a quotient; no prime claim is transferred.

Scope: the reference omission-host digit model.
