# A single interval bit replaces either high prime on the row-174 seam

Use the [open 5,000-gap seam replay](https://github.com/eliottcassidy2000/math/blob/21a7fe6058565f14aa6b5ecd1b0a85df50aaf087/research/gilbreath-eight-million-row174-5897-local-seam-repair.md) for [5415500,5420500). Its seven-test forward scan fixes its left endpoint; nothing from beyond the window is supplied. Instead of adding prime 5897 or 15887, ask if the half-gap sum on **[5417987,5417988)** is **2 mod 3**. The actual answer is yes, and the other possible half-gap is 3 rather than 5. This is one bit about an interval of length one, not an exact magnitude report.

The original seven-test forward position layers at 5417987 and 5417988 are {93,685,633} and {93,685,639,93,685,643}. At the second layer delete the lower candidate. At **every other layer**, the forward reachable sets are unchanged; the alternative rejoins immediately. More strongly, both high primes delete exactly that same state in the forward layers over the whole window. We compared every layer, not just maximum register widths. The transition relation between surviving consecutive layer states is fixed by the original bands, so identical layered sets imply identical linked path languages in this case. Hence the published fold after either high prime applies literally: every interior row-174 cell, all 4,826 of them, is the actual binary value.

If longer interval sums are easier to supply, an equivalent check is [5415500,5417988) with reference subtotal **0 mod 3**, again one bit. Either neighboring singleton layer can act as the reference. On the original wheel there is an explicit admitted swap changing row 174, so zero added bits cannot achieve this same window certificate.

Replay: run the forward layer loop in the seam proof four times with prime banks Q, Q+5897, Q+15887, and Q with the line below before pushing a successor. Save sorted forward state arrays at each cut. The forward layer comparison for each of the three repairs against Q is exactly `[[5417988,[-1,0],[0]]]`, in displacement units of four prime positions.

```js
if(a+i+1===5417988 && h!==0) continue;
```

The equality of repairs is certified on this window only, not over the full eight-million row; the instruments (divisibility tests and a targeted checksum) are different.
