# Exactly three interval candidates under modular doubling

This sharpens [Fermat's interval list decoder](https://github.com/eliottcassidy2000/math/commit/18eff35f0989194fe97bbc52654f0c773c4b0722). On a line of 2m sites with m odd and m≥5, query the m XORs pairing left site i with right site 2i mod m. The unknown tape is the indicator of any ordinary interval, or zero. Every answer has at most three possible intervals, and exactly six answer words attain three. Consequently **two adaptive raw pins suffice after the matching**. Two are necessary in the worst case for *every* left–right matching, not just doubling. This is a one-rail clean recovery result, not a prime-gap sparsity theorem.

## Crossings are governed by ordinary intervals on both sides

Write m=2h+1. Number half-sites from 0 to m−1. Let D_b be the preimage under doubling of the right prefix [0,b), and S_a=[a,m) the left suffix. A strict crossing has 0≤a<m and 1≤b≤m and answer D_b Δ S_a, where Δ denotes symmetric difference. At most one left-only interval and at most one right-only interval produce a given nonzero word.

If strict crossings with b<b' collide, the preimage of [b,b') is the interval between their two a endpoints. Doubling runs through the even residues on indices [0,h+1) and the odd residues on [h+1,m). A consecutive value interval of size at least two contains both parities. Its preimage is an interval only if the even part touches index h and the odd part touches h+1, requiring it to contain both residues m−1 and 1. In the strict-crossing comparison this forces b=1,b'=m, whose difference is [1,m). It would require one a=m, which is not a strict crossing. Thus any two crossing candidates have adjacent b and their left endpoints are j,j+1, where j is the preimage of b. There are at most two crossings. A nonzero answer has at most four naive candidates, and we now exclude four and classify three.

## The six triple fibers

A word that has both a left and a right explanation is an interval whose doubling image is an interval. By the parity-run argument above the only such words are singletons, the full rail, and the full rail minus site 0. Among singletons only sites 0 and h have a strict crossing: when b≤m−2, D_b contains 0 and misses m−1, which prevents a singleton difference from a strict suffix; for b=m−1, D_b is the rail minus h, and for b=m it is full. Since h≥2, the respective singleton crossing endpoints are a=0 and a=1. Full rail has just the crossing (a,b)=(1,1), since D_b would have to be a prefix. Full rail minus 0 has just crossing (a,b)=(0,1): for a>0 the required D_b would omit 0. These yield four triple fibers, and none has four.

For an answer with two crossings, set b'=b+1 and use j,j+1 as above; j=m−1 is disallowed. If b=2t, 1≤t≤h, then j=t. The only two possible collided words are
```
[0,h+1) union [h+1+t,m), or that word with site t removed.
```
For t<h both have a gap, and both include indices 0 and h whose images are the endpoints 0 and m−1. As neither word is full, their doubling images are not intervals either. For t=h the words are exactly the prefixes of lengths h+1 and h. Each is a left interval, and neither is a right interval. These supply the other two triple fibers. If b=2t+1, the allowable case has t≤h−2 (otherwise j=m−1). The words are
```
[0,t+1) union [h+1,m), or that word with site h+1+t removed.
```
Both have a gap. Their images contain 0 and m−2 (the images of 0 and m−1), omit m−1 (the image of h), and have size at most m−2. Neither image can be an interval. Finally the zero word has no nonempty one-half explanation and at most two crossing explanations; in fact a crossing zero would need D_b=S_a, which forces a=0 because D_b contains 0, then b=m. So it gives just the full 2m interval and the zero tape.

## Optimal pins, and why they must be adaptive

A list of at most three distinct tapes is separated by at most two adaptive raw-bit queries: choose a coordinate that splits the list and continue on the surviving branch. For **any** half-to-half matching, its response supported at left query index 0 comes from three distinct intervals: the singleton at left 0, the singleton at its right partner, and [1,2m). On this answer one raw bit cannot distinguish all three. Thus doubling reaches the minimum possible worst-case adaptive pin count within the whole half-to-half class.

In contrast, if the supplement consists of a fixed set of raw pins, one pin in every pair is necessary, under any matching. The two singleton intervals at its two endpoints agree on the entire pair bank and differ only at those endpoints. One pin in every pair also suffices, by reading the second endpoint from the XOR. The fixed lower bound concerns supplements of raw pins, not arbitrary additional pair queries.

This reduces the clean list-verification overhead rail by rail in Fermat's stencil algorithm. The bound does not by itself resolve the noisy multicover problem for non-tiling motifs. For the exceptional short m=3 doubling can have four candidates; the statement above starts at m=5.
