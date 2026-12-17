# Four marks with an erasure, five with one faulty report at 100,853

The [three raw parity marks that certify the 72nd append](https://github.com/eliottcassidy2000/math/blob/02edcb6ae20fb4a1cb3d903a0ee2c3ed97aad66f/research/gilbreath-deficient-reserve-three-mark-prime-certificate.md) apply at the 100,853 edge after 71 capped appends from 99,991. Here is a sharp robust version with the same inverse-Pascal relaxation, same full-gap cap 80, and target reserve 39:

* **One flagged erasure:** four physical marks are necessary and sufficient, even adaptively. Choose depths **9,501, 9,525, 9,565, 9,589**. Each true report is 1. Any three give exact reserve 39.
* **One unflagged bit error:** five physical reads in the worst case are necessary and sufficient with feedback. Use those same four reads. If all show 1, accept. If exactly one shows 0, reread that mark; accept if it now shows 1. Otherwise reject. The true trace always passes even if one physical report is wrong.

Here acceptance certifies the reserve against *every* allowed binary continuation whose ideal reports disagree with at most one of the received reports. Rereading means checking that parity independently with a fresh possible physical error, not reusing a corrupted stored bit. These are raw named site reads, not arbitrary linear queries or probability claims. Neither certification implies a forward cap for subsequent prime gaps.

## Why four honest reports and five in the worst case

A set of reports certifies in the presence of a possible one-bit error iff every deletion of one report still pins the minimum at least 39, with the retained reported values. This is exact: a deficient seed matches within one error iff it matches after some single deletion. The same deletion test also characterizes a bank guaranteed to survive one erasure on the actual values. As the best two true distinct pins give only 38, three reports cannot tolerate one erasure. On an honest one-error protocol path of length four, a repeated lane would let us delete a singleton to leave at most two distinct lanes (or there were at most two already). Repeated raw sites in one lane count as such repeats after subtracting their particular bits. Thus an honest branch in a purported four-report protocol must use four distinct lanes and, after each possible deletion, leave a successful honest triple.

The exact signed-lane decoder gives **335** successful triples and **45** four-lane sets with every triple successful. In each of the **180** choices of a four-lane set and its final report, flip that final bit. Some deletion then leaves a deficient binary seed: even the best of the 180 robust minima is only **37**. The four-read protocol must accept on the actual prime trace with that single final error, but it cannot accept because the same transcript has a deficient witness within its error allowance. This argument allows any ordering and interleaving because the adversary answers truthfully until the final report on that branch. The lower bound concerns this parity relaxation, not a decoder with extra information about genuine prime evolution.

For the five-read strategy, if all four reports are 1, every three-pin certificate works. If one initially reads 0 and its independent reread is 1, every ideal continuation has already spent its one error on that disagreement, so the other three reports must be exact. That again gives reserve 39. A second 0 or more than one initial 0 cannot be produced from the actual four ones with the stipulated error model. This decision argument is the counterpart of the [unrestricted trace-repair lower bound](https://github.com/eliottcassidy2000/math/blob/67efb9a6d1cc4d37845b8cd150b2d7c178cce5b0/research/gilbreath-parity-trace-global-adaptive-one-fault-optimum.md), but here we only certify a threshold, not reconstruct the whole word.

## Reproducible census

Construct the 162-site source tail and the particular inverse z and lane costs w exactly as in the three-mark note. Its starting binary offset is 8, the marked relative offset is 9,420, and the order is 71. For each lane i use the actual bit y_i at depth 9,499+i from the prime-residue Lucas stencil. Let reserve(J,f) run that note's same minimum-cost decoder with retained lane set J, pinning value y_i xor [i=f] in each retained lane i. Set f=-1 for true reports. Only the following additional enumeration is needed:
```js
const P=128, good = new Uint8Array(P**3);
const id=(i,j,k)=>(i*P+j)*P+k;
let triples=0, fours=0, bestAfterFlip=0, all=[];
for(let i=0;i<P;i++)for(let j=i+1;j<P;j++)for(let k=j+1;k<P;k++)
  triples += good[id(i,j,k)] = +(reserve([i,j,k],-1)>=39);
for(let i=0;i<P;i++)for(let j=i+1;j<P;j++)for(let k=j+1;k<P;k++)
  if(good[id(i,j,k)])for(let l=k+1;l<P;l++)
    if(good[id(i,j,l)] && good[id(i,k,l)] && good[id(j,k,l)]) {
      ++fours;let J=[i,j,k,l];all.push(J);
      for(const f of J)bestAfterFlip=Math.max(bestAfterFlip,
        Math.min(...J.map(d=>reserve(J.filter(x=>x!==d),f))));
    }
if(triples!==335||fours!==45||bestAfterFlip!==37||
   String(all[0])!=="2,26,66,90")throw Error("certificate");
```
The lane costs come from the old binary strip at 99,991; all four queried bits come only from half-gap parity through 100,853, not from the new integer wall. The next actual prime was 100,907, with gap 54. This is a finite robust certificate conditional on the already verified preceding block.
